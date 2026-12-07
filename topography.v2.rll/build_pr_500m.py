"""Direct 10m source -> cropped ~500m RLL test, preserving production config."""
import argparse
import json
import logging
import math
from pathlib import Path
from cli import load_config
from src.master import mosaic,build_tile,write_surface
from src.regions import Coastline,selection
from src.tiling import Grid
from src.sources import plan,save_json,sha256
from src.vvmex_rll import export
from src.qa import qa

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',default='topography.v2.rll/configs/pr.json')
    parser.add_argument('--vvmex-config',required=True,type=Path)
    parser.add_argument('--reference-nc',type=Path)
    parser.add_argument('--longitude-bounds',nargs=2,type=float,default=[-69,-64])
    parser.add_argument('--latitude-bounds',nargs=2,type=float,default=[17,19])
    parser.add_argument('--spacing-m',type=float,default=500)
    parser.add_argument('--output-dir',type=Path,default=Path('topography.v2.rll/outputs/pr_500m'))
    args=parser.parse_args();config=load_config(args.config);out=args.output_dir.resolve();out.mkdir(parents=True,exist_ok=True)
    from osgeo import gdal
    gdal.UseExceptions();gdal.SetCacheMax(128*1024*1024)
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(levelname)s %(message)s',handlers=[logging.StreamHandler(),logging.FileHandler(out/'pipeline.log')])
    model=json.loads(args.vvmex_config.read_text());h=model['grid']['horizontal'];geometry=h['geometry']
    radius=geometry.get('earth_radius_m',6371220.);w,e=args.longitude_bounds;s,n=args.latitude_bounds;ref_lat=(s+n)/2
    if e<=w or n<=s or args.spacing_m<=0:raise ValueError('Invalid crop or spacing')
    nx=round(radius*math.radians(e-w)*math.cos(math.radians(ref_lat))/args.spacing_m)
    ny=round(radius*math.radians(n-s)/args.spacing_m);grid=Grid.bounds([w,s,e,n],nx=nx,ny=ny)
    h['nx']=nx;h['ny']=ny;geometry['longitude_bounds_deg']=[w,e];geometry['latitude_bounds_deg']=[s,n]
    h['topology']={'q1':'bounded','q2':'bounded'}
    model['netcdf_reader']['source_file']=str(out/'rll_pr_only.nc')
    model['__description']='Cropped PR-only ~500m surface test; original tropical-band config is unchanged; no simulation validation requested'
    model_path=out/'rll_pr_only_config.json';save_json(model_path,model)
    report=plan(config)
    wc=mosaic(config['sources']['worldcover']);dem=mosaic(config['sources']['dem'])
    coast=Coastline(config['sources']['coastline_dir'],[w-.02,s-.02,e+.02,n+.02])
    geometry=selection(config['pr_mask_file'])
    logging.info('Direct native sources -> %dx%d cells, %.6f° latitude / %.6f° longitude',nx,ny,(n-s)/ny,(e-w)/nx)
    surface,status=build_tile(grid,wc,dem,coast,abs(dem.GetGeoTransform()[1]),scenario_geometry=geometry)
    if surface['source_valid_fraction'].min()<1-1e-5 or surface['dem_missing_land_fraction'].max()>1e-6:
        raise ValueError('Direct PR source support is incomplete; no model export written')
    write_surface(out/'surface.nc',grid,surface,{'scenario':'pr_only','source':'direct native PR USGS 3DEP + ESA WorldCover 2021 v200',
        'source_config_sha256':sha256(args.config),'model_config_sha256':sha256(model_path),
        'resampling':'native 10m geographic samples -> exact spherical overlap on arbitrary RLL edges; no 0.005-degree interpolation',
        'nominal_spacing_m':args.spacing_m,'reference_latitude_deg':ref_lat,'coverage_status':status,
        'datum_caveat':'NAD83 angular coordinates approximated as WGS84; local metre-scale uncertainty'})
    q=qa(out,grid,surface,config['surface']['land_threshold'])
    provenance={'scenario':'pr_only','source_config_sha256':sha256(args.config),'scenario_mask_sha256':sha256(config['pr_mask_file']),
        'history':'Native PR 10m rasters -> exact spherical overlap on ~500m RLL edges -> model terrain',
        'land_threshold':config['surface']['land_threshold'],'native_source_direct':'true'}
    validation=export(out/'rll_pr_only.nc',model_path,surface,config['surface']['land_threshold'],args.reference_nc,config['surface']['prototype_surface_params'],config['surface'].get('inland_water_terrain','preserve'),provenance)
    dx=radius*math.radians((e-w)/nx)*math.cos(math.radians(ref_lat));dy=radius*math.radians((n-s)/ny)
    q.update({'native_source_direct':True,'reference_latitude_deg':ref_lat,'dx_at_reference_lat_m':dx,'dy_m':dy,
        'dx_at_south_m':radius*math.radians((e-w)/nx)*math.cos(math.radians(s)),
        'dx_at_north_m':radius*math.radians((e-w)/nx)*math.cos(math.radians(n)),
        'input_vvmex_config_sha256':sha256(args.vvmex_config),'derived_vvmex_config':str(model_path),
        'schema_passed':validation['schema_passed']})
    save_json(out/'qa_summary.json',q);save_json(out/'source_manifest.json',report)
    print(json.dumps(q,indent=2))

if __name__=='__main__':main()

"""Audit every stored master independently, including intentional source gaps."""
import argparse
import json
from collections import Counter
from pathlib import Path
import numpy as np
from netCDF4 import Dataset
from cli import load_config
from src.master import read_surface
from src.sources import save_json,sha256
from src.tiling import CLASSES,tile_grid,tiles,tile_id

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',required=True)
    args=parser.parse_args();config=load_config(args.config)
    root=Path(config['storage']['master_dir'])
    manifest=json.loads((root/'tile_manifest.json').read_text())
    records=[]
    expected={tile_id(w,s) for w,s in tiles(config['region']['bounds'])}
    for key in sorted(expected&manifest['tiles'].keys()):
        record=manifest['tiles'][key];path=root/record['path']
        if sha256(path)!=record['sha256']:raise ValueError(f'{key}: checksum differs from manifest')
        grid,data=read_surface(path)
        canonical=tile_grid(round(grid.x[0]),round(grid.y[0]))
        if grid.shape!=(600,600):raise ValueError(f'{key}: noncanonical shape')
        np.testing.assert_allclose(grid.x,canonical.x,atol=1e-12,rtol=0)
        np.testing.assert_allclose(grid.y,canonical.y,atol=1e-12,rtol=0)
        for name,values in data.items():
            if not np.isfinite(values).all():raise ValueError(f'{key}: nonfinite {name}')
            if 'fraction' in name and (values.min()<-1e-6 or values.max()>1+1e-6):raise ValueError(f'{key}: invalid {name}')
        valid=data['source_valid_fraction']
        np.testing.assert_allclose(data['worldcover_fraction'].sum(axis=0),valid,atol=2e-5,rtol=0)
        np.testing.assert_allclose(data['land_fraction']+data['ocean_fraction']+data['inland_water_fraction'],valid,atol=2e-5,rtol=0)
        np.testing.assert_allclose(data['dem_land_valid_fraction']+data['dem_missing_land_fraction'],data['land_fraction'],atol=2e-5,rtol=0)
        supported=data['dem_land_valid_fraction']>0
        excess=data['elevation_land_mean_m']-data['elevation_land_max_m']
        if np.any(supported&(excess>.002)):raise ValueError(f'{key}: land mean exceeds overlapping native maximum')
        if data['elevation_land_std_m'].min()<0:raise ValueError(f'{key}: negative standard deviation')
        if not np.isin(data['worldcover_dominant'],np.r_[0,CLASSES]).all():raise ValueError(f'{key}: invalid categorical class')
        ctl=path.with_suffix('.ctl')
        if not ctl.is_file():raise ValueError(f'{key}: missing CTL')
        undef=next(l for l in ctl.read_text().splitlines() if l.startswith('UNDEF '))
        float(undef.split()[1])
        if len(undef.split())!=2:raise ValueError(f'{key}: UNDEF must be numeric only')
        area=grid.area()/1e6
        records.append({'tile':key,'status':record['status'],'sha256':record['sha256'],
            'land_km2':float(np.sum(area*data['land_fraction'])),
            'unknown_km2':float(np.sum(area*(1-valid))),
            'missing_dem_land_km2':float(np.sum(area*data['dem_missing_land_fraction'])),
            'maximum_native_land_height_m':float(data['elevation_land_max_m'].max())})
    report={'checks_passed':True,'expected_tiles':len(expected),'checked_tiles':len(records),
        'pending_tiles':sorted(expected-manifest['tiles'].keys()),
        'status_counts':dict(Counter(r['status'] for r in records)),
        'note':'Source gaps remain explicit; this audit does not certify selected-region coverage until aggregation succeeds.',
        'tiles':records}
    destination=Path(config['storage']['output_dir'])/'master_validation.json'
    save_json(destination,report)
    print(json.dumps({k:v for k,v in report.items() if k not in ('tiles','pending_tiles')},indent=2))

if __name__=='__main__':main()

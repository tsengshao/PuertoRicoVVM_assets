#!/usr/bin/env python3
"""Run from any directory; all configured paths are relative to config file."""
import argparse
import json
import logging
import os
import shutil
import sys
import zipfile
from pathlib import Path
os.environ.setdefault('PROJ_NETWORK','OFF')
from src.sources import plan,fetch,download,save_json,sha256,GSHHG_URL
from src.tiling import Grid,tiles

def load_config(path):
    path=Path(path).resolve();config=json.loads(path.read_text());base=path.parent
    for name in ('cache_dir','master_dir','output_dir'):
        p=Path(config['storage'][name]);config['storage'][name]=str((base/p).resolve())
    for name in ('dem','worldcover'):
        if name in config['sources']:config['sources'][name]=[str((base/p).resolve()) for p in config['sources'][name]]
    config['sources']['coastline_dir']=str((base/config['sources']['coastline_dir']).resolve())
    config['mask_file']=str((base/config['mask_file']).resolve())
    if config.get('pr_mask_file'):config['pr_mask_file']=str((base/config['pr_mask_file']).resolve())
    if config['master']!={'resolution_deg':.005,'tile_size_deg':3,'crs':'EPSG:4326','lon_bounds_deg':[0,360],'lat_bounds_deg':[-60,60]}:
        raise ValueError('This schema version implements the canonical EPSG:4326 0.005°, 3° tile grid')
    storage=config['storage']
    for name in ('max_working_memory_gb','max_download_gb'):
        if storage[name]<=0:raise ValueError(f'{name} must be positive')
    if not 0<config['surface']['land_threshold']<=1:raise ValueError('land_threshold must be in (0,1]')
    Path(storage['cache_dir']).mkdir(parents=True,exist_ok=True)
    Path(storage['output_dir']).mkdir(parents=True,exist_ok=True)
    return config

def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command',choices=['plan','fetch','fetch-coastline','build-master','derive','export-vvmex','validate'])
    parser.add_argument('--config',type=Path,required=True)
    parser.add_argument('--region',help='Must match the region name in config')
    parser.add_argument('--resolution',type=float,nargs='+',default=[.01,.025,.05,.1,.25])
    parser.add_argument('--bounds',type=float,nargs=4,metavar=('WEST','SOUTH','EAST','NORTH'))
    parser.add_argument('--scenario',choices=['native_land','mc_only','pr_only','all_ocean'],default='native_land')
    parser.add_argument('--output',type=Path)
    parser.add_argument('--vvmex-config',type=Path)
    parser.add_argument('--vvmex-repo',type=Path)
    parser.add_argument('--reference-nc',type=Path)
    parser.add_argument('--dry-run',action='store_true')
    parser.add_argument('--force',action='store_true')
    parser.add_argument('--datasets',nargs='+',choices=['dem','worldcover'],help='Limit acquisition to selected sources; masters still require both')
    parser.add_argument('--ready-only',action='store_true',help='Build only tiles whose planned raster sources have already been fetched')
    args=parser.parse_args(argv);config=load_config(args.config)
    if args.datasets:config['sources']['datasets']=args.datasets
    if args.region and args.region!=config['region']['name']:raise ValueError('--region differs from configured region')
    output=Path(config['storage']['output_dir'])
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(levelname)s %(message)s',
                        handlers=[logging.StreamHandler(),logging.FileHandler(output/'pipeline.log')])
    if args.command=='fetch-coastline':
        record={'url':GSHHG_URL,'path':str(Path(config['storage']['cache_dir'])/'gshhg-shp-2.3.7.zip')}
        info=download(record,args.force)
        with zipfile.ZipFile(record['path']) as z:
            for name in z.namelist():
                if name.startswith('GSHHS_shp/f/') and '..' not in Path(name).parts:
                    destination=Path(config['sources']['coastline_dir'])/name;destination.parent.mkdir(parents=True,exist_ok=True)
                    with z.open(name) as source,destination.open('wb') as target:shutil.copyfileobj(source,target)
        print(json.dumps(info,indent=2));return
    if args.command in ('plan','fetch'):
        report=fetch(config,args.force) if args.command=='fetch' and not args.dry_run else plan(config)
        print(json.dumps({k:v for k,v in report.items() if k!='sources'},indent=2));print(f"Source tiles: {len(report['sources'])}")
        print(f"Canonical master tiles: {len(list(tiles(config['region']['bounds'])))}; working stripe estimate <0.5GB")
        return
    if args.command=='build-master':
        if args.dry_run:print(f"{len(list(tiles(config['region']['bounds'])))} tiles, 600×600 each; stripe working estimate <0.5GB");return
        if config['storage']['max_working_memory_gb']<.5:raise ValueError('Master needs max_working_memory_gb >=0.5')
        from src.master import build
        build(config,args.force,args.ready_only);return
    if args.command in ('export-vvmex','validate'):
        if args.vvmex_config is None or args.output is None:parser.error('--vvmex-config and --output are required')
        from src.vvmex_rll import load_grid,export,validate
        generator=args.vvmex_repo/'tools/generate_init_nc.py' if args.vvmex_repo else None
        if generator is not None and not generator.is_file():raise FileNotFoundError(generator)
        model,grid,zup=load_grid(args.vvmex_config)
        estimate=grid.shape[0]*grid.shape[1]*200
        print(f'RLL grid {grid.shape[1]}×{grid.shape[0]}×{len(zup)}, working estimate {estimate/1e9:.2f} GB, uncompressed file ~{(grid.shape[0]*grid.shape[1]*(160+len(zup)))/1e9:.2f} GB')
        if args.dry_run:return
        if args.command=='validate':print(json.dumps(validate(args.output,args.vvmex_config,args.reference_nc),indent=2));return
        if estimate>config['storage']['max_working_memory_gb']*1e9:raise ValueError('Target exceeds memory safety limit')
        from src.derive import aggregate
        surface=aggregate(config,grid,args.scenario)
        provenance={'scenario':args.scenario,'source_config_sha256':sha256(args.config),'land_threshold':config['surface']['land_threshold']}
        manifest=Path(config['storage']['master_dir'])/'tile_manifest.json'
        if args.scenario!='all_ocean':provenance['master_manifest_sha256']=sha256(manifest)
        mask_path=config.get('pr_mask_file') if args.scenario=='pr_only' else config.get('mask_file')
        if args.scenario in ('pr_only','mc_only'):provenance['scenario_mask_sha256']=sha256(mask_path)
        if generator is not None:provenance['reference_generator_sha256']=sha256(generator)
        report=export(args.output,args.vvmex_config,surface,config['surface']['land_threshold'],args.reference_nc,config['surface']['prototype_surface_params'],config['surface'].get('inland_water_terrain','preserve'),provenance)
        report['scenario']=args.scenario
        if generator is not None:report['reference_generator_sha256']=sha256(generator)
        save_json(args.output.with_suffix('.validation.json'),report)
        print(json.dumps(report,indent=2))
        print(f"Model config currently points to {model['netcdf_reader']['source_file']}; export is {args.output.resolve()}")
        return
    if args.command=='derive':
        from src.derive import aggregate
        from src.master import write_surface
        from src.qa import qa
        bounds=args.bounds or config['region']['bounds']
        for resolution in args.resolution:
            grid=Grid.bounds(bounds,resolution)
            estimate=grid.shape[0]*grid.shape[1]*160
            if args.dry_run:print(f'{resolution:g}°: {grid.shape}, working estimate {estimate/1e9:.2f} GB');continue
            if estimate>config['storage']['max_working_memory_gb']*1e9:raise ValueError('Target exceeds memory safety limit')
            dest=output/args.scenario/f'{resolution:g}deg';dest.mkdir(parents=True,exist_ok=True)
            surface=aggregate(config,grid,args.scenario)
            write_surface(dest/'surface.nc',grid,surface,{'scenario':args.scenario,'source':'direct spherical integration of 0.005-degree canonical master'})
            qa(dest,grid,surface,config['surface']['land_threshold'],config.get('qa',{}).get('zooms'))
            manifest=output/'source_manifest.json'
            if manifest.exists():shutil.copyfile(manifest,dest/'source_manifest.json')
            logging.info('derived %s',dest)

if __name__=='__main__':
    try:main()
    except Exception:
        logging.exception('Pipeline failed');sys.exit(1)

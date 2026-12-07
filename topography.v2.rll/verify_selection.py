"""Audit selected MC coverage and warm reproducible polygon fraction caches."""
import argparse
import json
from pathlib import Path
import numpy as np
from cli import load_config
from src.master import read_surface
from src.regions import selection,cached_mask_fraction
from src.sources import sha256,save_json
from src.tiling import tiles,tile_grid,tile_id

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',required=True)
    args=parser.parse_args();config=load_config(args.config)
    geometry=selection(config['mask_file'])
    checksum=sha256(config['mask_file'])
    cache=Path(config['storage']['cache_dir'])/'mask_fraction'/checksum
    root=Path(config['storage']['master_dir'])
    manifest=json.loads((root/'tile_manifest.json').read_text())
    report={'mask_sha256':checksum,'tiles':[],'pending_tiles':[],'unknown_selected_km2':0.,'missing_dem_selected_km2':0.,'unsupported_land_selected_km2':0.}
    for i,(west,south) in enumerate(tiles(config['region']['bounds'])):
        grid=tile_grid(west,south);key=tile_id(west,south)
        m=cached_mask_fraction(grid,geometry,cache)
        if np.any(m):
            if key not in manifest['tiles']:report['pending_tiles'].append(key)
            else:
                _,data=read_surface(root/manifest['tiles'][key]['path'])
                area=grid.area()*m/1e6
                unknown=float(np.sum(area*(1-data['source_valid_fraction'])))
                missing=float(np.sum(area*data['dem_missing_land_fraction']))
                unsupported=float(np.sum(area*data['land_fraction']*(data['dem_land_valid_fraction']<1e-9)))
                report['unknown_selected_km2']+=unknown;report['missing_dem_selected_km2']+=missing
                report['unsupported_land_selected_km2']+=unsupported
                report['tiles'].append({'tile':key,'unknown_selected_km2':unknown,'missing_dem_selected_km2':missing,'unsupported_land_selected_km2':unsupported})
        if i%12==0:print(f'Selection coverage: {i+1}/336 grid tiles; pending selected: {len(report["pending_tiles"])}',flush=True)
    report['complete_selected_coverage']=not report['pending_tiles'] and report['unknown_selected_km2']<.001 and report['missing_dem_selected_km2']<.001 and report['unsupported_land_selected_km2']<.001
    save_json(Path(config['storage']['output_dir'])/'selection_coverage.json',report)
    print(json.dumps({k:v for k,v in report.items() if k!='tiles'},indent=2))

if __name__=='__main__':main()

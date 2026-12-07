"""Scenario transformation and direct conservative aggregation from tiles."""
import json
from pathlib import Path
import numpy as np
from .tiling import CLASSES, Grid
from .master import read_surface, FIELDS
from .regrid import integrate, angular_area,maximum
from .regions import selection, cached_mask_fraction
from .sources import sha256

def aggregate(config,target,scenario):
    if scenario not in ('native_land','mc_only','pr_only','all_ocean'):raise ValueError('Unknown scenario')
    data={k:np.zeros(target.shape,dtype='f4') for k in FIELDS}
    data['worldcover_fraction']=np.zeros((11,)+target.shape,dtype='f4')
    if scenario=='all_ocean':
        data['worldcover_fraction'][7]=1;data['ocean_fraction'][:]=1
        data['source_valid_fraction'][:]=1;data['dem_valid_fraction'][:]=1
        data['worldcover_dominant']=np.full(target.shape,80,dtype='u1')
        return data
    # Coverage must not acquire artificial unknown area from float32 sums of
    # tiny angular integrals. Physical output fields remain compact float32.
    data['source_valid_fraction']=np.zeros(target.shape,dtype='f8')
    data['elevation_land_max_m'][:]=-np.inf
    mask_path=config.get('pr_mask_file') if scenario=='pr_only' else config.get('mask_file')
    if scenario=='pr_only' and not mask_path:raise ValueError('pr_only requires pr_mask_file in config; run prepare_pr_mask.py')
    geom=selection(mask_path) if scenario in ('mc_only','pr_only') else None
    mask_cache=Path(config['storage']['cache_dir'])/'mask_fraction'/sha256(mask_path) if geom is not None else None
    def selected_fraction(grid):
        if geom is None:return np.ones(grid.shape)
        return cached_mask_fraction(grid,geom,mask_cache)
    # Expected scenario support is integrated on the same 0.005° lattice as
    # observations, with all outside-selection cells forced to model ocean.
    if geom is not None:
        from .tiling import tiles,tile_grid
        expected=np.zeros(target.shape,dtype='f8')
        w,s,e,n=geom.bounds
        for west,south in tiles([w,s,e,n]):
            grid=tile_grid(west,south)
            m=selected_fraction(grid)
            _accumulate(expected,m,grid,target)
        data['ocean_fraction'][:]=angular_area(target)-expected
        data['source_valid_fraction'][:]=angular_area(target)-expected
        data['dem_valid_fraction'][:]=data['ocean_fraction']
        data['worldcover_fraction'][7]=data['ocean_fraction']
    root=Path(config['storage']['master_dir']);manifest_path=root/'tile_manifest.json'
    if not manifest_path.exists():raise FileNotFoundError('Master tile_manifest.json missing; run build-master')
    manifest=json.loads(manifest_path.read_text())
    for key,record in manifest['tiles'].items():
        if 'bounds' in record:
            from shapely.geometry import box
            west,south,east,north=record['bounds'];west%=360;east=west+(record['bounds'][2]-record['bounds'][0])
            if north<=target.y[0] or south>=target.y[-1]:continue
            if geom is not None and not geom.intersects(box(west,south,east,north)):continue
        path=root/record['path']
        grid,source=read_surface(path)
        if grid.y[-1]<=target.y[0] or grid.y[0]>=target.y[-1]:continue
        if not any(grid.x[-1]+v>target.x[0] and grid.x[0]+v<target.x[-1] for v in (-360,0,360)):continue
        m=selected_fraction(grid)
        if not np.any(m):continue
        land=source['land_fraction']*m
        dem_support=source['dem_land_valid_fraction']*m
        for name in ['land_fraction','ocean_fraction','inland_water_fraction','source_valid_fraction','dem_valid_fraction','dem_land_valid_fraction','dem_missing_land_fraction']:
            _accumulate(data[name],source[name]*m,grid,target)
        _accumulate(data['worldcover_fraction'],source['worldcover_fraction']*m,grid,target)
        _accumulate(data['elevation_land_mean_m'],source['elevation_land_mean_m']*dem_support,grid,target)
        _accumulate(data['elevation_land_std_m'],(source['elevation_land_std_m']**2+source['elevation_land_mean_m']**2)*dem_support,grid,target)
        _accumulate(data['slope_land_mean_percent'],source['slope_land_mean_percent']*dem_support,grid,target)
        _accumulate_max(data['elevation_land_max_m'],source['elevation_land_max_m'],grid,target,land>0)
    denominator=angular_area(target)
    support=data['dem_land_valid_fraction'].copy()
    for name in ['elevation_land_mean_m','elevation_land_std_m','slope_land_mean_percent']:
        data[name]=np.divide(data[name],support,out=np.zeros(target.shape,dtype='f4'),where=support>0)
    data['elevation_land_std_m']=np.sqrt(np.maximum(data['elevation_land_std_m']-data['elevation_land_mean_m']**2,0))
    data['elevation_land_max_m'][~np.isfinite(data['elevation_land_max_m'])]=0
    for name in ['land_fraction','ocean_fraction','inland_water_fraction','source_valid_fraction','dem_valid_fraction','dem_land_valid_fraction','dem_missing_land_fraction','worldcover_fraction']:
        data[name]/=denominator
        data[name]=np.clip(data[name],0,1)
    missing=data['source_valid_fraction']<1-1e-5
    dem_missing=(data['dem_missing_land_fraction']>1e-6)|((data['land_fraction']>1e-6)&(data['dem_land_valid_fraction']<1e-9))
    if missing.any() or dem_missing.any():
        locations=[]
        for j,i in zip(*np.nonzero(missing|dem_missing)):
            locations.append({'lon':float(target.lon[i]),'lat':float(target.lat[j]),'land_fraction':float(data['land_fraction'][j,i]),
                              'dem_support':float(data['dem_land_valid_fraction'][j,i]),'dem_missing':float(data['dem_missing_land_fraction'][j,i])})
            if len(locations)==10:break
        raise ValueError(f'Incomplete required source coverage: {int(missing.sum())} cells with unknown land cover, {int(dem_missing.sum())} with missing DEM land support; build/fetch missing tiles. Missing is not ocean. First locations: {locations}')
    data['worldcover_dominant']=CLASSES[data['worldcover_fraction'].argmax(axis=0)]
    return data

def _windows(grid,target):
    for shift in (-360,0,360):
        w,s,e,n=grid.x[0]+shift,grid.y[0],grid.x[-1]+shift,grid.y[-1]
        xs=np.flatnonzero((target.x[:-1]<e-1e-10)&(target.x[1:]>w+1e-10))
        ys=np.flatnonzero((target.y[:-1]<n-1e-10)&(target.y[1:]>s+1e-10))
        if len(xs) and len(ys):
            a,b,c,d=ys[0],ys[-1]+1,xs[0],xs[-1]+1
            yield a,b,c,d,Grid(target.x[c:d+1]-shift,target.y[a:b+1])

def _accumulate(out,values,grid,target):
    for a,b,c,d,sub in _windows(grid,target):out[...,a:b,c:d]+=integrate(values,grid,sub)

def _accumulate_max(out,values,grid,target,valid):
    maximum(values,grid,target,valid,out)

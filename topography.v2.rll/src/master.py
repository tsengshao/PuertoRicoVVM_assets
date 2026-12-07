"""Build canonical tiles one bounded geographic source stripe at a time."""
import json
import logging
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import numpy as np
from netCDF4 import Dataset
from .tiling import CLASSES, Grid, tiles, tile_grid, tile_id, RADIUS
from .sources import plan, save_json, sha256, intersects
from .regions import Coastline
from .regrid import coarsen, integrate, angular_area, maximum

LOG=logging.getLogger(__name__)
FIELDS=['land_fraction','ocean_fraction','inland_water_fraction','source_valid_fraction',
        'dem_valid_fraction','dem_land_valid_fraction','dem_missing_land_fraction','elevation_land_mean_m',
        'elevation_land_max_m','elevation_land_std_m','slope_land_mean_percent']

def write_surface(path,grid,data,attributes):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);temp=path.with_suffix('.nc.part')
    with Dataset(temp,'w',format='NETCDF4') as ds:
        ds.setncatts({'Conventions':'CF-1.8','crs':'EPSG:4326','array_order':'lat,lon',
                     'longitude_convention':'unwrapped increasing; canonical tiles 0_to_360',
                     'bounds_deg':json.dumps([grid.x[0],grid.y[0],grid.x[-1],grid.y[-1]]),
                     'fraction_denominator':'entire spherical cell; unknown=1-source_valid_fraction',**attributes})
        ds.createDimension('lat',len(grid.lat));ds.createDimension('lon',len(grid.lon));ds.createDimension('worldcover_class',11)
        ds.createDimension('bounds',2)
        for name,values,units,axis,edges in [('lat',grid.lat,'degrees_north','Y',grid.y),('lon',grid.lon,'degrees_east','X',grid.x)]:
            v=ds.createVariable(name,'f8',(name,));v[:]=values;v.units=units;v.axis=axis;v.bounds=name+'_bounds'
            ds.createVariable(name+'_bounds','f8',(name,'bounds'))[:]=np.stack([edges[:-1],edges[1:]],axis=1)
        ds.createVariable('worldcover_class','u1',('worldcover_class',))[:]=CLASSES
        for name,values in data.items():
            dims=('worldcover_class','lat','lon') if values.ndim==3 else ('lat','lon')
            dtype='u1' if name=='worldcover_dominant' else 'f4'
            v=ds.createVariable(name,dtype,dims,zlib=True,complevel=4,shuffle=True)
            v.set_var_chunk_cache(size=2*1024*1024,nelems=1009,preemption=.75)
            v[:]=values
            v.units='m' if name.startswith('elevation_') else ('%' if 'slope' in name else '1')
    temp.replace(path)
    from .grads import write_ctl
    write_ctl(path)

def read_surface(path):
    with Dataset(path) as ds:
        xb=ds['lon_bounds'][:];yb=ds['lat_bounds'][:]
        grid=Grid(np.r_[xb[:,0],xb[-1,1]],np.r_[yb[:,0],yb[-1,1]])
        data={k:np.asarray(ds[k][:]) for k in list(FIELDS)+['worldcover_fraction','worldcover_dominant'] if k in ds.variables}
        return grid,data

def mosaic(paths):
    from osgeo import gdal
    if not paths:return None
    return gdal.BuildVRT('',[str(p) for p in paths],resolution='highest')

def warp(source,bounds,nx,ny,method='near'):
    from osgeo import gdal
    if source is None:return np.full((ny,nx),np.nan)
    if bounds[0]<-180 or bounds[2]>180:
        edges=np.linspace(bounds[0],bounds[2],nx+1)
        centers=(edges[:-1]+edges[1:])/2
        if np.any((centers<-180)|(centers>=180)):
            result=np.full((ny,nx),np.nan,dtype='f4')
            for shift in (-360,0,360):
                columns=np.flatnonzero((centers+shift>=-180)&(centers+shift<180))
                if not len(columns):continue
                a,b=columns[0],columns[-1]+1
                sub=[edges[a]+shift,bounds[1],edges[b]+shift,bounds[3]]
                result[:,a:b]=warp(source,sub,b-a,ny,method)
            return result
    # Local PR input is NAD83 geographic. Explicit angular identity is the
    # documented ballpark datum approximation; unavailable regional grids must
    # not cause GDAL to silently skip output windows.
    from osgeo import osr
    source_crs=osr.SpatialReference(wkt=source.GetProjection())
    approximate=source_crs.GetAuthorityCode(None)=='4269'
    ds=gdal.Warp('',source,format='MEM',srcSRS='EPSG:4326' if approximate else None,dstSRS='EPSG:4326',outputBounds=bounds,
                 width=nx,height=ny,resampleAlg=method,dstNodata=float('nan'),outputType=gdal.GDT_Float32,
                 warpOptions=['NUM_THREADS=1'],multithread=False)
    if ds is None:raise RuntimeError(f'Raster warp failed: {bounds}')
    return ds.ReadAsArray()

def block_fraction(values,fine,target):
    """Exact fast path only for this aligned 60×60 native WC lattice."""
    fy,fx=fine.shape[0]//target.shape[0],fine.shape[1]//target.shape[1]
    if not np.allclose(fine.x[::fx],target.x,rtol=0,atol=1e-10) or not np.allclose(fine.y[::fy],target.y,rtol=0,atol=1e-10):
        raise ValueError('Block aggregation requires precisely aligned edges')
    weights=np.diff(np.sin(np.deg2rad(fine.y))).reshape(target.shape[0],fy)
    weights/=np.diff(np.sin(np.deg2rad(target.y)))[:,None]*fx
    blocks=values.reshape(target.shape[0],fy,target.shape[1],fx).sum(axis=3)
    return np.einsum('abc,ab->ac',blocks,weights)

def build_tile(grid,wc,dem,coast,dem_resolution,chunk_rows=2,scenario_geometry=None):
    """WC at native 10m; DEM at its geographic native spacing; memory < 256MB.

    Fractions integrate spherical source pixels. Land-DEM moments exclude water
    and missing support. Slope uses the DEM metric, not degrees as metres.
    """
    from osgeo import gdal
    ny,nx=grid.shape
    data={k:np.zeros(grid.shape,dtype='f4') for k in FIELDS}
    data['worldcover_fraction']=np.zeros((11,ny,nx),dtype='f4')
    west=grid.x[0];west=west-360 if west>=180 else west
    width=grid.x[-1]-grid.x[0]
    tile_bounds=[west,grid.y[0],west+width,grid.y[-1]]
    if coast.ocean_tile(tile_bounds):
        data['ocean_fraction'][:]=1;data['source_valid_fraction'][:]=1;data['dem_valid_fraction'][:]=1
        data['worldcover_fraction'][7]=1;data['worldcover_dominant']=np.full(grid.shape,80,dtype='u1')
        return data,'verified_ocean_GSHHG'
    # At 10m, four master rows = 240 x 36000 pixels, never an entire tile.
    if scenario_geometry is not None:
        from shapely import prepare,contains_xy
        from shapely.geometry import box
        prepare(scenario_geometry)
    wcgt=wc.GetGeoTransform() if wc is not None else (0,1/12000,0,0,0,-1/12000)
    wx,wy=abs(wcgt[1]),abs(wcgt[5])
    def snap(value,origin,spacing,upper=False):
        pixel=(value-origin)/spacing
        if abs(pixel-round(pixel))<1e-7:pixel=round(pixel)
        return origin+(np.ceil(pixel) if upper else np.floor(pixel))*spacing
    for start in range(0,ny,chunk_rows):
        stop=min(start+chunk_rows,ny);s,n=grid.y[start],grid.y[stop]
        bounds=[west,s,west+width,n]
        outside_selection=(scenario_geometry is not None and not scenario_geometry.intersects(box(west%360,s,west%360+width,n)))
        if outside_selection or coast.ocean_tile(bounds):
            data['ocean_fraction'][start:stop]=1;data['source_valid_fraction'][start:stop]=1
            data['dem_valid_fraction'][start:stop]=1;data['worldcover_fraction'][7,start:stop]=1
            continue
        fw=snap(west,wcgt[0],wx);fe=snap(west+width,wcgt[0],wx,True)
        fs=snap(s,wcgt[3],wy);fn=snap(n,wcgt[3],wy,True)
        fine_nx,fine_ny=round((fe-fw)/wx),round((fn-fs)/wy)
        fine=Grid.bounds([fw,fs,fe,fn],nx=fine_nx,ny=fine_ny)
        target=Grid(grid.x+(west-grid.x[0]),grid.y[start:stop+1])
        classes=warp(wc,[fw,fs,fe,fn],fine_nx,fine_ny)[::-1]
        valid=np.isin(classes,CLASSES)
        hierarchy=coast.raster([fw,fs,fe,fn],fine_nx,fine_ny)[::-1]
        if scenario_geometry is not None:
            eligible=contains_xy(scenario_geometry,(fine.lon%360)[None,:],fine.lat[:,None])
            classes[~eligible]=80;hierarchy[~eligible]=0;valid|=~eligible
        open_ocean=hierarchy==0
        # GSHHG-verified ocean remains valid if WC is absent. Inland gaps remain unknown.
        classes[open_ocean]=80;valid|=open_ocean
        land=valid & (classes!=80) & ~np.isin(hierarchy,[2,4])
        inland=valid & ~open_ocean & ~land
        aligned=(fine.shape[0]%(stop-start)==0 and fine.shape[1]%nx==0)
        if aligned:
            fy,fx=fine.shape[0]//(stop-start),fine.shape[1]//nx
            aligned=np.allclose(fine.x[::fx],target.x,rtol=0,atol=1e-10) and np.allclose(fine.y[::fy],target.y,rtol=0,atol=1e-10)
        def average(values):return block_fraction(values,fine,target) if aligned else coarsen(values.astype('f4'),fine,target)
        for k,c in enumerate(CLASSES):data['worldcover_fraction'][k,start:stop]=average(classes==c)
        for name,values in [('land_fraction',land),('ocean_fraction',open_ocean),('inland_water_fraction',inland),('source_valid_fraction',valid)]:
            data[name][start:stop]=average(values)
        # DEM windows include one pixel on each side for slope continuity.
        dx=dem_resolution;dy=abs(dem.GetGeoTransform()[5]) if dem else dx
        ox,oy=(dem.GetGeoTransform()[0],dem.GetGeoTransform()[3]) if dem else (0,0)
        dw=ox+np.floor((west-dx-ox)/dx)*dx;de=ox+np.ceil((west+width+dx-ox)/dx)*dx
        dsouth=oy+np.floor((s-dy-oy)/dy)*dy;dnorth=oy+np.ceil((n+dy-oy)/dy)*dy
        dnx,dny=round((de-dw)/dx),round((dnorth-dsouth)/dy)
        dg=Grid.bounds([dw,dsouth,de,dnorth],nx=dnx,ny=dny)
        heights=warp(dem,[dw,dsouth,de,dnorth],dnx,dny,'near')
        gy,gx=np.gradient(heights)
        slope=100*np.hypot(gy/(RADIUS*np.deg2rad(dy)),gx/(RADIUS*np.deg2rad(dx)*np.cos(np.deg2rad(dg.lat[::-1]))[:,None]))
        # Evaluate the native DEM footprint at every original WC land sample.
        # Testing WC only at 90m DEM centres drops narrow coasts/small islands.
        # Nearest lookup retains native DEM values; it adds no height detail.
        ix=np.searchsorted(dg.x,fine.lon,side='right')-1
        iy=np.searchsorted(dg.y,fine.lat,side='right')-1
        if ix.min()<0 or iy.min()<0 or ix.max()>=dnx or iy.max()>=dny:
            raise ValueError('DEM halo does not cover native land samples')
        h=heights[::-1][iy[:,None],ix[None,:]]
        dv=np.isfinite(h);lv=land&dv
        sl=slope[::-1][iy[:,None],ix[None,:]]
        support=average(lv)
        mean=np.divide(average(np.where(lv,h,0)),support,out=np.zeros(target.shape),where=support>0)
        second=np.divide(average(np.where(lv,h*h,0)),support,out=np.zeros(target.shape),where=support>0)
        data['elevation_land_mean_m'][start:stop]=mean
        data['elevation_land_std_m'][start:stop]=np.sqrt(np.maximum(second-mean*mean,0))
        data['dem_land_valid_fraction'][start:stop]=support
        data['dem_valid_fraction'][start:stop]=average(dv|open_ocean)
        data['dem_missing_land_fraction'][start:stop]=average(land&~dv)
        slope_valid=lv & np.isfinite(sl)
        slopesupport=average(slope_valid)
        data['slope_land_mean_percent'][start:stop]=np.divide(average(np.where(slope_valid,sl,0)),slopesupport,out=np.zeros(target.shape),where=slopesupport>0)
        if aligned:
            maxima=np.where(lv,h,-np.inf).reshape(stop-start,fy,nx,fx).max(axis=(1,3))
            data['elevation_land_max_m'][start:stop]=np.where(np.isfinite(maxima),maxima,0)
        else:
            data['elevation_land_max_m'][start:stop]=maximum(h,fine,target,lv)
        LOG.info('stripe %s:%s / %s',start,stop,ny) if start%100==0 else None
    data['worldcover_dominant']=CLASSES[np.argmax(data['worldcover_fraction'],axis=0)]
    data['worldcover_dominant'][data['source_valid_fraction']==0]=0
    incomplete=(data['source_valid_fraction'].min()<1-1e-5 or data['dem_missing_land_fraction'].max()>1e-6)
    return data,'source_missing' if incomplete else 'observed'

_COAST=None

def _init_worker(directory,bounds):
    global _COAST
    from osgeo import gdal
    gdal.UseExceptions();gdal.SetCacheMax(64*1024*1024)
    _COAST=Coastline(directory,bounds)

def _build_one(task):
    west,south,path,selected,local=task
    path=Path(path)
    wcpaths=[r['path'] for r in selected if r['kind']=='worldcover' and Path(r['path']).is_file()]
    dempaths=[r['path'] for r in selected if r['kind']=='dem' and Path(r['path']).is_file()]
    LOG.info('build %s (%d WC, %d DEM sources)',tile_id(west,south),len(wcpaths),len(dempaths))
    wc=mosaic(wcpaths);dem=mosaic(dempaths)
    demres=abs(dem.GetGeoTransform()[1]) if dem else 1/1200
    data,status=build_tile(tile_grid(west,south),wc,dem,_COAST,demres)
    write_surface(path,tile_grid(west,south),data,{
        'source_region':'puerto_rico' if local else 'maritime_continent','coverage_status':status,
        'source_files':json.dumps([r['path'] for r in selected]),
        'coastline':'GSHHG 2.3.7 full L1-L4; pixel centers at WC/native DEM resolution',
        'land_source':'WorldCover 2021 v200 + GSHHG hierarchy',
        'elevation_source':'USGS 3DEP NAD83; explicit angular identity to WGS84, metre-scale datum approximation' if local else 'Copernicus GLO-90 2021 DSM; EGM2008 heights',
        'resampling':'WC native 1/12000 degree spherical fractions; native-aligned DEM values sampled nearest at WC land centres; valid land-only moments',
        'processing_version':'native_land_support_v2',
        'resolution_deg':.005})
    bounds=[west if west<180 else west-360,south,(west if west<180 else west-360)+3,south+3]
    return tile_id(west,south),{'path':path.name,'status':status,'sha256':sha256(path),'bounds':bounds,
        'source_valid_min':float(data['source_valid_fraction'].min()),'source_valid_mean':float(data['source_valid_fraction'].mean()),
        'dem_missing_land_fraction_max':float(data['dem_missing_land_fraction'].max())}

def build(config,force=False,ready_only=False):
    from osgeo import gdal
    gdal.UseExceptions();gdal.SetCacheMax(128*1024*1024)
    manifest=plan(config)
    w,s,e,n=config['region']['bounds']
    coast_bounds=[np.floor(w/3)*3-.02,np.floor(s/3)*3-.02,np.ceil(e/3)*3+.02,np.ceil(n/3)*3+.02]
    root=Path(config['storage']['master_dir']);root.mkdir(parents=True,exist_ok=True)
    index_path=root/'tile_manifest.json';index=json.loads(index_path.read_text()) if index_path.exists() else {'schema_version':1,'tiles':{}}
    records=manifest['sources'];local=config['sources']['kind']=='local'
    tasks=[]
    for west,south in tiles(config['region']['bounds']):
        key=tile_id(west,south);path=root/(key+'.nc')
        bounds=[west if west<180 else west-360,south,(west if west<180 else west-360)+3,south+3]
        selected=[r for r in records if local or intersects(r['bounds'],[bounds[0]-.01,bounds[1]-.01,bounds[2]+.01,bounds[3]+.01])]
        if path.exists() and key in index['tiles'] and not force:
            with Dataset(path) as ds:
                same_sources=set(json.loads(getattr(ds,'source_files','[]')))=={r['path'] for r in selected}
                same_version=getattr(ds,'processing_version','')=='native_land_support_v2'
            if same_sources and same_version:
                LOG.info('reuse %s',key);continue
            LOG.info('source list or processing version changed: rebuild %s',key)
        missing=[r for r in selected if not Path(r['path']).is_file()]
        if missing:
            if ready_only:LOG.info('pending sources %s (%d files)',key,len(missing));continue
            raise FileNotFoundError(f"{key}: {len(missing)} source files not fetched; first missing: {missing[0]['path']}")
        tasks.append((west,south,str(path),selected,local))
    workers=int(config['storage'].get('build_workers',1))
    if not 1<=workers<=16:raise ValueError('build_workers must be 1..16')
    if workers*1.+.3>config['storage']['max_working_memory_gb']:raise ValueError('Worker count exceeds measured-memory guard: 1GB/worker + 0.3GB coordinator')
    LOG.info('Build %d pending tiles, %d workers',len(tasks),workers)
    if workers==1:
        _init_worker(config['sources']['coastline_dir'],coast_bounds)
        for task in tasks:
            key,record=_build_one(task);index['tiles'][key]=record;save_json(index_path,index)
    else:
        with ProcessPoolExecutor(max_workers=workers,initializer=_init_worker,
                                 initargs=(config['sources']['coastline_dir'],coast_bounds)) as pool:
            jobs={pool.submit(_build_one,task):task for task in tasks}
            for i,job in enumerate(as_completed(jobs)):
                key,record=job.result();index['tiles'][key]=record;save_json(index_path,index)
                LOG.info('Completed %d/%d tiles: %s',i+1,len(tasks),key)
    return index

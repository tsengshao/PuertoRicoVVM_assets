"""Config-driven RLL adapter matching the supplied 2026-09-22 VVMex generator."""
import json
from pathlib import Path
import numpy as np
from netCDF4 import Dataset
from scipy import ndimage
from .tiling import Grid
from .surface_params import parameters
from .sources import save_json,sha256

FLOAT_FIELDS=['lon','lat','topo','height','Tg','albedo','gvf','lai','shdmax','shdmin']+[f'{p}{i}' for p in ('sm','sl') for i in range(1,5)]
INT_FIELDS=['sea_land_ice_mask','vegtype','soiltype','slopetype']
UNITS={'lon':'degrees_east','lat':'degrees_north','topo':'grid','height':'km','Tg':'K',
       'albedo':'%','gvf':'%','lai':'m2/m2','shdmax':'%','shdmin':'%',
       'sea_land_ice_mask':'flag','vegtype':'category','soiltype':'category','slopetype':'category',
       **{f'{p}{i}':'m3/m3' for p in ('sm','sl') for i in range(1,5)}}

def load_grid(path):
    path=Path(path);config=json.loads(path.read_text())
    horizontal=config['grid']['horizontal'];vertical=config['grid']['vertical'];geometry=horizontal['geometry']
    if geometry['kind'] not in ('regular_latlon','latlon','rll'):raise ValueError('Only regular_latlon geometry is supported')
    for key in ('nx','ny','n_halo_cells'):
        if type(horizontal[key]) is not int or horizontal[key]<1:raise ValueError(f'Invalid horizontal.{key}')
    if type(vertical['nz']) is not int or vertical['nz']<2:raise ValueError('nz must be >=2')
    topology=horizontal.get('topology',{})
    if set(topology)!={'q1','q2'} or any(v not in ('periodic','bounded') for v in topology.values()):
        raise ValueError('Explicit topology.q1 and .q2 (periodic|bounded) required')
    lon=geometry['longitude_bounds_deg'];lat=geometry['latitude_bounds_deg']
    if lon[1]<=lon[0] or lat[1]<=lat[0]:raise ValueError('VVMex requires increasing edge bounds; unwrap dateline-crossing longitude')
    grid=Grid.bounds([lon[0],lat[0],lon[1],lat[1]],nx=horizontal['nx'],ny=horizontal['ny'])
    enabled=[k for k,v in config.get('dynamics',{}).get('tracers',{}).items() if v.get('enable',True)]
    if enabled:raise ValueError(f'User-defined tracer initialization required for {enabled}; supply fields through the VVMex generator before exporting')
    known=set(FLOAT_FIELDS+INT_FIELDS+['nx','ny','nz','time','mask'])
    for dimensions,names in config.get('netcdf_reader',{}).get('variables_to_read',{}).items():
        unknown=set(names)-known
        if unknown:raise ValueError(f'Unsupported configured {dimensions} fields: {sorted(unknown)}')
        for name in names:
            expected='3d' if name=='mask' else ('1d' if name in ('nx','ny','nz','time') else '2d')
            if dimensions!=expected:raise ValueError(f'{name} must be requested as {expected}')
    zup=vertical_grid(vertical,path.parent)
    return config,grid,zup

def vertical_grid(v,base=Path('.')):
    nz=v['nz'];dz=float(v['dz']);dz1=float(v.get('dz1',dz));kind=v.get('type','default')
    if min(dz,dz1)<=0 or not np.isfinite([dz,dz1]).all():raise ValueError('Invalid vertical spacing')
    if kind not in ('default','taiwanvvm','rcemip'):raise ValueError(f'Unsupported vertical type: {kind}')
    domain=15000. # exact supplied generator convention, documented explicitly
    if dz==domain:raise ValueError('Supplied generator vertical formula is singular for dz=15000')
    cz2=(dz-dz1)/(dz*(domain-dz));cz1=1-cz2*domain
    z=np.arange(nz,dtype='f8')*dz;z*=cz1+cz2*z
    if kind=='taiwanvvm':
        if cz2==0:raise ValueError('Supplied taiwanvvm generator divides by zero when dz=dz1; use default')
        kt=int((1-cz1)/cz2/2/dz);kt1=int(z[max(0,min(kt-1,nz-1))]/dz1+.999)
        for k in range(2,kt1):
            kc=k-1
            for kk in range(nz-1,kc,-1):z[kk]=z[kk-1]+dz1
            if kc<nz:z[kc]=z[kc-1]+dz1
    if kind=='rcemip':
        p=Path(v['rcemip_grid_data_path']);p=p if p.is_absolute() else base/p
        lines=p.read_text().splitlines()[1:];z[0]=0
        for k in range(1,nz):z[k]=float(lines[k-1].split()[0]) if k-1<len(lines) else 2*z[k-1]-z[k-2]
    if not np.isfinite(z).all() or np.any(np.diff(z)<=0):raise ValueError('Vertical grid must be finite and increasing')
    return z

def cave_correct(topo,land,topology,max_iterations=10000):
    result=topo.copy();changed=np.zeros(topo.shape,bool);iterations=0
    for iterations in range(max_iterations):
        neighbors=[np.roll(result,1,1),np.roll(result,-1,1),np.roll(result,1,0),np.roll(result,-1,0)]
        minimum=np.minimum.reduce(neighbors)
        caves=land & (minimum>result)
        if topology['q1']=='bounded':caves[:,[0,-1]]=False
        if topology['q2']=='bounded':caves[[0,-1],:]=False
        if not caves.any():break
        result[caves]=minimum[caves];changed|=caves
    else:raise ValueError('Cave correction did not converge')
    return result,{'corrected_cells':int(changed.sum()),'iterations':iterations,'max_index_change':int((result-topo).max()),'land_sea_changes':0}

def cave_mask(topo,topology):
    minimum=np.minimum.reduce([np.roll(topo,1,1),np.roll(topo,-1,1),np.roll(topo,1,0),np.roll(topo,-1,0)])
    caves=minimum>topo
    if topology['q1']=='bounded':caves[:,[0,-1]]=False
    if topology['q2']=='bounded':caves[[0,-1],:]=False
    return caves

def island_interior_water_mask(land,topology):
    """v1 erosion/flood-fill/dilation policy with per-axis topology.

    This classifies model-grid internal lakes and narrow river segments for
    terrain only. It never changes the physical source or surface categories.
    """
    structure=ndimage.generate_binary_structure(2,1);water=~land
    def padded(a,constant):
        a=np.pad(a,((1,1),(0,0)),mode='wrap' if topology['q2']=='periodic' else 'constant',
                 **({} if topology['q2']=='periodic' else {'constant_values':constant}))
        return np.pad(a,((0,0),(1,1)),mode='wrap' if topology['q1']=='periodic' else 'constant',
                      **({} if topology['q1']=='periodic' else {'constant_values':constant}))
    core=ndimage.binary_erosion(padded(water,True),structure=structure)[1:-1,1:-1]
    seed=np.zeros_like(land,bool)
    if topology['q2']=='bounded':seed[0]=core[0];seed[-1]=core[-1]
    if topology['q1']=='bounded':seed[:,0]=core[:,0];seed[:,-1]=core[:,-1]
    if not seed.any() and topology['q1']=='periodic' and topology['q2']=='periodic':
        labels,count=ndimage.label(core,structure)
        if count:
            sizes=np.bincount(labels.ravel());sizes[0]=0;seed=labels==sizes.argmax()
    ocean_core=ndimage.binary_propagation(seed,mask=core,structure=structure)
    # Flood through periodic seams until all seam-connected components join.
    while True:
        joined=ocean_core.copy()
        if topology['q1']=='periodic':joined[:,0]|=ocean_core[:,-1]&core[:,0];joined[:,-1]|=ocean_core[:,0]&core[:,-1]
        if topology['q2']=='periodic':joined[0]|=ocean_core[-1]&core[0];joined[-1]|=ocean_core[0]&core[-1]
        if np.array_equal(joined,ocean_core):break
        ocean_core=ndimage.binary_propagation(joined,mask=core,structure=structure)
    ocean=ndimage.binary_dilation(padded(ocean_core,False),structure=structure)[1:-1,1:-1]&water
    return water&~ocean

def terrain_water_mask(land,topology,water_policy):
    if water_policy=='preserve':return np.zeros_like(land)
    if water_policy=='v1':return island_interior_water_mask(land,topology)
    if water_policy=='isolated_cell':return cave_mask(land.astype('i1'),topology)
    raise ValueError('inland_water_terrain must be preserve, v1 or isolated_cell')

def terrain(surface,config,zup,threshold,water_policy='preserve'):
    halo=config['grid']['horizontal']['n_halo_cells'];land=surface['land_fraction']>=threshold
    height=surface['elevation_land_mean_m']
    if not np.isfinite(height[land]).all():raise ValueError('Invalid land elevation')
    negative_land=int(np.sum(land & (height<0)))
    height=np.where(land,np.maximum(height,0),0) # physical sources remain unchanged
    if np.any(height[land]>=zup[-2]):raise ValueError('Terrain reaches uppermost usable model levels')
    # Generator starts at topo_f=2; finds bracket beginning at z_up[1].
    index=np.searchsorted(zup,height,side='right')-1
    index=np.clip(index,0,len(zup)-2)
    fraction=(height-zup[index])/(zup[index+1]-zup[index])
    topo_f=np.where(height<zup[1],2,index+1+np.floor(fraction+.5).astype(int))
    topology=config['grid']['horizontal']['topology']
    inland=terrain_water_mask(land,topology,water_policy)
    terrain_mask=land|inland
    topo=np.where(terrain_mask,topo_f+halo-2,0).astype('i4')
    topo,qa=cave_correct(topo,terrain_mask,topology)
    remaining=cave_mask(topo,topology)
    if np.any(remaining&terrain_mask) or (water_policy!='preserve' and remaining.any()):raise ValueError('Model terrain still contains four-neighbour caves')
    qa['caves_remaining_all']=int(remaining.sum())
    qa['inland_water_terrain_policy']=water_policy
    qa['inland_water_terrain_cells']=int(inland.sum())
    qa['inland_water_max_model_height_m']=float(zup[np.max(topo[inland])-(halo-1)]) if inland.any() else 0
    qa['negative_land_heights_clamped_to_zero']=negative_land
    blocked=np.where(topo>=halo,topo-(halo-1),1)
    quantized=np.where(terrain_mask,zup[np.clip(blocked,0,len(zup)-1)]/1000,0)
    qa['max_height_change_m']=float(np.max(np.abs(quantized[land]*1000-height[land]))) if land.any() else 0
    return topo,blocked,quantized,qa

def export(path,config_path,surface,threshold=.5,reference=None,prototype=True,water_policy='preserve',attributes=None,*,surface_fields=None,copy_reference_grid=False):
    if not prototype:raise ValueError('Independent soil/temperature/climatology not configured; enable prototype_surface_params explicitly')
    config,grid,zup=load_grid(config_path)
    topo,blocked,height,qa=terrain(surface,config,zup,threshold,water_policy)
    out=parameters(surface,threshold) if surface_fields is None else dict(surface_fields)
    out['topo']=topo;out['height']=height
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);temp=path.with_suffix('.nc.part')
    ref=Dataset(reference) if reference else None
    try:
        mid=np.r_[(zup[:-1]+zup[1:])/2,zup[-1]+(zup[-1]-zup[-2])/2]
        x,y=grid.lon,grid.lat
        if copy_reference_grid:
            if ref is None:raise ValueError('Copying coordinates requires a reference NetCDF')
            for name,values in [('nx',x),('ny',y),('nz',mid)]:
                np.testing.assert_allclose(ref[name][:],values,rtol=0,atol=1e-12)
            x,y,mid=(np.asarray(ref[name][:]) for name in ('nx','ny','nz'))
        with Dataset(temp,'w',format='NETCDF4') as ds:
            ds.setncatts({'Conventions':'CF-1.8','title':'VVMex spatial initial conditions',
                         'source':'topography.v2.rll; supplied VVMex generate_init_nc.py conventions',
                         'prototype_surface_params':'soil from WC; Tg=300K; soil moisture=0.3054033; seasonal shd=GVF',
                         'config_sha256':sha256(config_path),'terrain_qa':json.dumps(qa),
                         'inland_water_terrain_policy':water_policy,
                         'history':'Spherical surface aggregation -> configured VVMex RLL grid',**(attributes or {})})
            for name,size in [('nx',grid.shape[1]),('ny',grid.shape[0]),('nz',len(zup)),('time',1)]:ds.createDimension(name,size)
            for name,values,units,axis in [('nx',x,'degrees_east','X'),('ny',y,'degrees_north','Y'),('nz',mid,'m','Z'),('time',[0.],'seconds since 1970-01-01 00:00:00 UTC','T')]:
                v=ds.createVariable(name,'f8',(name,));v[:]=values;v.units=units;v.axis=axis
                v.standard_name={'nx':'longitude','ny':'latitude','nz':'altitude','time':'time'}[name]
                if name=='nz':v.positive='up'
                if name=='time':v.calendar='proleptic_gregorian'
            for name in FLOAT_FIELDS+INT_FIELDS:
                v=ds.createVariable(name,'f8' if name in FLOAT_FIELDS else 'i4',('ny','nx'),zlib=True,complevel=4,chunksizes=(min(64,grid.shape[0]),min(512,grid.shape[1])))
                v.set_var_chunk_cache(size=4*1024*1024,nelems=1009,preemption=.75)
                v.units=UNITS[name]
                if ref is not None:
                    v.setncatts({k:val for k,val in ref[name].__dict__.items() if k!='_FillValue'})
                for j in range(0,grid.shape[0],64):
                    end=min(j+64,grid.shape[0])
                    values=np.broadcast_to(x,(end-j,grid.shape[1])) if name=='lon' else np.broadcast_to(y[j:end,None],(end-j,grid.shape[1])) if name=='lat' else out[name][j:end]
                    v[j:end,:]=values
            mask=ds.createVariable('mask','i1',('nz','ny','nx'),zlib=True,complevel=4,chunksizes=(1,min(64,grid.shape[0]),min(512,grid.shape[1])))
            mask.set_var_chunk_cache(size=4*1024*1024,nelems=1009,preemption=.75)
            mask.units='T/F';mask.long_name='3D atmospheric mask (0 = terrain inside, 1 = free atmosphere)'
            for k in range(len(zup)):mask[k]=(k>=blocked).astype('i1')
    finally:
        if ref is not None:ref.close()
    temp.replace(path)
    from .grads import write_ctl
    write_ctl(path)
    report=validate(path,config_path,reference)
    import resource
    report['peak_process_rss_gb']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024/1e9
    report['terrain']=qa;save_json(path.with_suffix('.validation.json'),report)
    save_json(path.with_suffix('.terrain_checks.json'),report['terrain_checks'])
    return report

def validate(path,config_path,reference=None):
    config,grid,zup=load_grid(config_path);checked=[]
    with Dataset(path) as ds:
        for variable in ds.variables.values():
            if variable.ndim>=2:variable.set_var_chunk_cache(size=4*1024*1024,nelems=1009,preemption=.75)
        for k,n in [('nx',grid.shape[1]),('ny',grid.shape[0]),('nz',len(zup)),('time',1)]:
            if len(ds.dimensions[k])!=n:raise ValueError(f'{k} dimension mismatch')
        np.testing.assert_allclose(ds['nx'][:],grid.lon,atol=1e-12,rtol=0);np.testing.assert_allclose(ds['ny'][:],grid.lat,atol=1e-12,rtol=0)
        mid=np.r_[(zup[:-1]+zup[1:])/2,zup[-1]+(zup[-1]-zup[-2])/2]
        np.testing.assert_array_equal(ds['nz'][:],mid);np.testing.assert_array_equal(ds['time'][:],[0.])
        for name in FLOAT_FIELDS+INT_FIELDS:
            v=ds[name]
            if v.dimensions!=('ny','nx') or v.units!=UNITS[name]:raise ValueError(f'{name} schema mismatch')
            if str(v.dtype)!=('float64' if name in FLOAT_FIELDS else 'int32'):raise ValueError(f'{name} dtype mismatch')
            checked.append(name)
        if ds['mask'].dimensions!=('nz','ny','nx') or str(ds['mask'].dtype)!='int8':raise ValueError('mask schema mismatch')
        halo=config['grid']['horizontal']['n_halo_cells']
        water_policy=getattr(ds,'inland_water_terrain_policy','preserve')
        topo_all=np.asarray(ds['topo'][:],dtype='i4');land_all=np.asarray(ds['sea_land_ice_mask'][:])==1
        inland=(~land_all & (topo_all>0) if water_policy=='shoreline_lakes' else
                terrain_water_mask(land_all,config['grid']['horizontal']['topology'],water_policy))
        terrain_all=land_all|inland
        if not np.array_equal(ds['topo'][:],topo_all):raise ValueError('topo contains non-integer indices')
        caves=cave_mask(topo_all,config['grid']['horizontal']['topology'])
        if np.any(caves&terrain_all) or (water_policy!='preserve' and caves.any()):raise ValueError('Remaining terrain caves')
        terrain_checks={'land_topo_min':int(topo_all[land_all].min()) if land_all.any() else None,
            'land_topo_max':int(topo_all[land_all].max()) if land_all.any() else None,
            'terrain_topo_min':int(topo_all[terrain_all].min()) if terrain_all.any() else None,
            'land_single_cell_caves_remaining':int((caves&land_all).sum()),
            'water_single_cell_caves_remaining':int((caves&~land_all).sum()),
            'all_single_cell_caves_remaining':int(caves.sum()),'water_terrain_policy':water_policy,
            'interior_water_terrain_cells':int(inland.sum()),'exterior_ocean_topo_unique':np.unique(topo_all[~terrain_all]).tolist()}
        for j in range(0,grid.shape[0],64):
            sl=slice(j,min(j+64,grid.shape[0]));land=ds['sea_land_ice_mask'][sl,:]==1;topo=ds['topo'][sl,:]
            terrain_mask=land|inland[sl,:]
            if np.any(topo[~terrain_mask]!=0) or np.any(topo[terrain_mask]<halo):raise ValueError('Invalid terrain indices')
            blocked=np.where(topo>=halo,topo-(halo-1),1).astype(int)
            expected=np.where(terrain_mask,zup[np.clip(blocked,0,len(zup)-1)]/1000,0)
            np.testing.assert_array_equal(ds['height'][sl,:],expected)
            for k in range(len(zup)):np.testing.assert_array_equal(ds['mask'][k,sl,:],k>=blocked)
            for name in FLOAT_FIELDS+INT_FIELDS:
                values=ds[name][sl,:]
                if np.ma.getmaskarray(values).any() or not np.isfinite(values).all():raise ValueError(f'Invalid values in {name}')
            np.testing.assert_allclose(ds['lon'][sl,:],np.broadcast_to(grid.lon,topo.shape),rtol=0,atol=1e-12)
            np.testing.assert_allclose(ds['lat'][sl,:],np.broadcast_to(grid.lat[sl,None],topo.shape),rtol=0,atol=1e-12)
        if reference:
            with Dataset(reference) as ref:
                if set(ds.variables)!=set(ref.variables):raise ValueError('Reference variable set differs')
                for name in ref.variables:
                    if ds[name].dimensions!=ref[name].dimensions or ds[name].dtype!=ref[name].dtype:raise ValueError(f'{name} differs from reference schema')
                    for attribute in ('units','axis','positive','calendar','standard_name'):
                        if getattr(ds[name],attribute,None)!=getattr(ref[name],attribute,None):raise ValueError(f'{name}.{attribute} differs from reference')
    return {'schema_passed':True,'reference_nc':str(reference) if reference else None,'variables_checked':checked+['mask'],
            'terrain_checks':terrain_checks,
            'dimensions':{'nx':grid.shape[1],'ny':grid.shape[0],'nz':len(zup)},'sha256':sha256(path),
            'vvmex_actual_smoke':'not run; user requested NetCDF generation and validation only'}

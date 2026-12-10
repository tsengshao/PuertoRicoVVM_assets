"""Complete DTYPE netcdf descriptors, opened with `open file.ctl`.

Uses explicit dimension lists; WorldCover's non-spatial class dimension is
exposed as eleven individually named 2-D fields using numeric array indices.
Reference: GrADS SDFdescriptorfile.html (GrADS 2.2.1 documentation).
"""
from pathlib import Path
import re
import numpy as np
from netCDF4 import Dataset

ALIASES={'land_fraction':'landfrac','ocean_fraction':'oceanfrac','inland_water_fraction':'lakefrac',
         'water_fraction':'waterfrac',
         'source_valid_fraction':'srcvalid','dem_valid_fraction':'demvalid','dem_land_valid_fraction':'demlandvalid',
         'dem_missing_land_fraction':'demmissing','elevation_land_mean_m':'elevmean',
         'elevation_land_max_m':'elevmax','elevation_land_std_m':'elevstd',
         'slope_land_mean_percent':'slopepct','worldcover_dominant':'worldcover',
         'sea_land_ice_mask':'landmask'}
WC_NAMES=['treefrac','shrubfrac','grassfrac','cropfrac','urbanfrac','barefrac',
          'snowfrac','waterfrac','wetlandfrac','mangrovefrac','mossfrac']

def axis_line(name,values):
    values=np.asarray(values,dtype=float)
    if len(values)==1:return [f'{name} 1 LINEAR {values[0]:.15g} 1']
    if len(values)>1 and np.allclose(np.diff(values),values[1]-values[0],rtol=1e-9,atol=1e-11):
        return [f'{name} {len(values)} LINEAR {values[0]:.15g} {values[1]-values[0]:.15g}']
    # Each descriptor record stays below the documented 255-character limit.
    lines=[];current=f'{name} {len(values)} LEVELS '
    for value in values:
        item=f'{value:.15g}'
        if len(current)+len(item)>180:lines.append(current.strip());current=''
        current+=item+' '
    if current:lines.append(current.strip())
    return lines

def write_ctl(nc_path):
    nc_path=Path(nc_path);path=nc_path.with_suffix('.ctl')
    with Dataset(nc_path) as ds:
        model='nx' in ds.dimensions
        xname,yname=('nx','ny') if model else ('lon','lat')
        if xname not in ds.variables or yname not in ds.variables:raise ValueError('CTL needs rectilinear lon/lat coordinate variables')
        records=[];aliases=set()
        for name,v in ds.variables.items():
            if v.dimensions==(yname,xname):
                alias=ALIASES.get(name,re.sub('[^a-z0-9]','',name.lower()))
                if len(alias)>15:raise ValueError(f'Add a GrADS alias for {name}')
                if alias in aliases:raise ValueError(f'Duplicate GrADS alias: {alias}')
                aliases.add(alias)
                description=getattr(v,'long_name',name).replace('\n',' ')[:110]
                records.append(f'{name}=>{alias} 0 y,x {description} [{getattr(v,"units","1")}]')
            elif v.dimensions==('nz',yname,xname):
                alias=re.sub('[^a-z0-9]','',name.lower());aliases.add(alias)
                records.append(f'{name}=>{alias} {len(ds.dimensions["nz"])} z,y,x {name} [{getattr(v,"units","1")}]')
            elif v.dimensions==('worldcover_class',yname,xname):
                for k,alias in enumerate(WC_NAMES):
                    records.append(f'{name}=>{alias} 0 {k},y,x WorldCover class {int(ds["worldcover_class"][k])} area fraction [1]')
            elif v.dimensions==('noah_class',yname,xname):
                classes=ds['noah_class']
                for k,(category,meaning) in enumerate(zip(classes[:],classes.flag_meanings.split())):
                    alias=f'noah{int(category):02d}frac'
                    records.append(f'{name}=>{alias} 0 {k},y,x {meaning} area fraction [1]')
        z=ds['nz'][:] if model else np.array([1.])
        lines=[f'DSET ^{nc_path.name}','DTYPE netcdf',f'TITLE {nc_path.stem}',
               'UNDEF -9.99e8',
               '* Geographic axes are cell centers; arrays have ascending latitude.',
               '* WorldCover class fields use zero-based NetCDF class-plane indices.']
        lines+=axis_line('XDEF',ds[xname][:]);lines+=axis_line('YDEF',ds[yname][:]);lines+=axis_line('ZDEF',z)
        lines+=['TDEF 1 LINEAR 00Z01JAN1970 1HR',f'VARS {len(records)}',*records,'ENDVARS']
    temp=path.with_suffix('.ctl.part');temp.write_text('\n'.join(lines)+'\n');temp.replace(path)
    return path

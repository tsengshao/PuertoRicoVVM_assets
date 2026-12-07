"""Numerical coverage, area and categorical QA plus reproducible maps."""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/rll-matplotlib')
import numpy as np
from .sources import save_json

def qa(directory,grid,data,threshold=.5,zooms=None):
    from pathlib import Path
    directory=Path(directory);directory.mkdir(parents=True,exist_ok=True)
    fraction=data['worldcover_fraction'];valid=data['source_valid_fraction'];area=grid.area()
    np.testing.assert_allclose(fraction.sum(axis=0),valid,atol=2e-5,rtol=0)
    np.testing.assert_allclose(data['land_fraction']+data['ocean_fraction']+data['inland_water_fraction'],valid,atol=2e-5,rtol=0)
    if np.any(fraction < -1e-6) or np.any(fraction>1+1e-6):raise ValueError('Invalid class fractions')
    support=data['dem_land_valid_fraction']>0
    if np.any(support&(data['elevation_land_mean_m']>data['elevation_land_max_m']+.002)):
        raise ValueError('Land mean exceeds overlapping native maximum')
    report={'shape':list(grid.shape),'bounds':[float(grid.x[0]),float(grid.y[0]),float(grid.x[-1]),float(grid.y[-1])],
            'fractional_land_km2':float(np.sum(area*data['land_fraction'])/1e6),
            'ocean_km2':float(np.sum(area*data['ocean_fraction'])/1e6),
            'inland_water_km2':float(np.sum(area*data['inland_water_fraction'])/1e6),
            'missing_coverage_km2':float(np.sum(area*(1-valid))/1e6),
            'missing_dem_land_km2':float(np.sum(area*data['dem_missing_land_fraction'])/1e6),
            'binary_land_threshold':threshold,
            'fractional_land_lost_in_ocean_cells_km2':float(np.sum(area*data['land_fraction']*(data['land_fraction']<threshold))/1e6),
            'maximum_land_mean_m':float(data['elevation_land_mean_m'].max()),
            'maximum_source_elevation_m':float(data['elevation_land_max_m'].max()),
            'fractions_passed':True}
    save_json(directory/'qa_summary.json',report)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    for name,field in [('elevation',data['elevation_land_mean_m']),('land_fraction',data['land_fraction']),
                       ('worldcover',data['worldcover_dominant']),('missing_coverage',1-valid)]:
        fig,ax=plt.subplots(figsize=(12,5),layout='constrained')
        image=ax.pcolormesh(grid.x,grid.y,field,shading='flat',rasterized=True)
        fig.colorbar(image,ax=ax);ax.set(xlabel='Longitude (°E)',ylabel='Latitude (°N)',title=name)
        fig.savefig(directory/f'map_{name}.png',dpi=130);plt.close(fig)
    for name,bounds in (zooms or {}).items():
        west,south,east,north=bounds
        ix=np.flatnonzero((grid.x[:-1]<east)&(grid.x[1:]>west))
        iy=np.flatnonzero((grid.y[:-1]<north)&(grid.y[1:]>south))
        if not len(ix) or not len(iy):continue
        a,b,c,d=iy[0],iy[-1]+1,ix[0],ix[-1]+1
        fig,axes=plt.subplots(1,2,figsize=(12,5),layout='constrained')
        for ax,field,label in zip(axes,[data['elevation_land_mean_m'],data['land_fraction']],['Land mean elevation (m)','Land fraction']):
            image=ax.pcolormesh(grid.x[c:d+1],grid.y[a:b+1],field[a:b,c:d],shading='flat',rasterized=True)
            fig.colorbar(image,ax=ax);ax.set(xlim=(west,east),ylim=(south,north),xlabel='Longitude (°E)',ylabel='Latitude (°N)',title=label)
        fig.suptitle(name.replace('_',' '));fig.savefig(directory/f'zoom_{name}.png',dpi=150);plt.close(fig)
    return report

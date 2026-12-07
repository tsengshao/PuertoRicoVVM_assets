"""GSHHG hierarchy and versioned geographic island selection."""
import json
import hashlib
from pathlib import Path
import numpy as np
from shapely.geometry import shape, box
from shapely.ops import unary_union
from shapely.affinity import translate
from shapely import STRtree, make_valid
from .sources import geographic_windows

class Coastline:
    def __init__(self,directory,bounds=None):
        from osgeo import ogr
        self.levels={}
        for level in range(1,5):
            path=Path(directory)/'GSHHS_shp/f'/f'GSHHS_f_L{level}.shp'
            if not path.exists():raise FileNotFoundError(f'GSHHG L{level} missing: {path}; run fetch-coastline')
            ds=ogr.Open(str(path));geoms=[];layer=ds.GetLayer()
            seen=set()
            for window in geographic_windows(bounds) if bounds is not None else [None]:
                if window is not None:layer.SetSpatialFilterRect(*window)
                for feature in layer:
                    if feature.GetFID() in seen:continue
                    seen.add(feature.GetFID())
                    g=shape(json.loads(feature.GetGeometryRef().ExportToJson()))
                    if g.is_valid:geoms.append(g)
                    else:geoms.append(make_valid(g))
            self.levels[level]=(geoms,STRtree(geoms))

    def raster(self,bounds,nx,ny):
        from osgeo import gdal,ogr,osr
        w,s,e,n=bounds
        ds=gdal.GetDriverByName('MEM').Create('',nx,ny,1,gdal.GDT_Byte)
        ds.SetGeoTransform((w,(e-w)/nx,0,n,0,-(n-s)/ny));ds.SetProjection('EPSG:4326')
        extent=box(w,s,e,n)
        for level,(geoms,tree) in self.levels.items():
            vector=ogr.GetDriverByName('Memory').CreateDataSource('')
            crs=osr.SpatialReference();crs.ImportFromEPSG(4326)
            layer=vector.CreateLayer('coast',crs,ogr.wkbUnknown)
            for shift in (-360,0,360):
                query=translate(extent,xoff=-shift)
                for idx in tree.query(query,predicate='intersects'):
                    geometry=translate(geoms[idx].intersection(query),xoff=shift)
                    if geometry.is_empty:continue
                    feature=ogr.Feature(layer.GetLayerDefn());feature.SetGeometry(ogr.CreateGeometryFromWkb(geometry.wkb));layer.CreateFeature(feature)
            if layer.GetFeatureCount()==0:continue
            gdal.RasterizeLayer(ds,[1],layer,burn_values=[level])
        return ds.ReadAsArray()

    def ocean_tile(self,bounds):
        extent=box(*bounds)
        return all(len(self.levels[1][1].query(translate(extent,xoff=-shift),predicate='intersects'))==0 for shift in (-360,0,360))

def selection(path):
    data=json.loads(Path(path).read_text())
    geometries=[]
    for feature in data['features']:
        g=shape(feature['geometry'])
        if g.bounds[0]<0:
            negative=g.intersection(box(-180,-90,0,90))
            positive=g.intersection(box(0,-90,360,90))
            if not negative.is_empty:geometries.append(translate(negative,xoff=360))
            if not positive.is_empty:geometries.append(positive)
        else:geometries.append(g)
    return unary_union(geometries)

def cached_mask_fraction(grid,geometry,cache):
    cache=Path(cache);cache.mkdir(parents=True,exist_ok=True)
    fingerprint=hashlib.sha256(grid.x.tobytes()+grid.y.tobytes()).hexdigest()[:16]
    path=cache/f'{int(grid.x[0]):03d}_{int(grid.y[0]):+03d}_{fingerprint}.npz'
    if path.exists():
        with np.load(path) as saved:return saved['fraction']
    fraction=mask_fraction(grid,geometry)
    temp=path.with_suffix('.npz.part')
    with temp.open('wb') as f:np.savez_compressed(f,fraction=fraction)
    temp.replace(path)
    return fraction

def mask_fraction(grid,geometry):
    """Exact spherical area of polygon intersections (geodesic latitude integral).

    Along straight lon/lat polygon segments integrate sin(latitude) analytically.
    This matches the cell-area definition used by conservative regridding.
    """
    from shapely import box as boxes, covers, intersects, prepare
    out=np.zeros(grid.shape,dtype='f4')
    tile=box(grid.x[0],grid.y[0],grid.x[-1],grid.y[-1])
    if not geometry.intersects(tile):return out
    if geometry.covers(tile):out[:]=1;return out
    geometry=geometry.intersection(tile)
    # Bound iteration by the polygon envelope, avoiding a global loop.
    w,s,e,n=geometry.bounds
    xs=np.flatnonzero((grid.x[:-1]<e)&(grid.x[1:]>w))
    ys=np.flatnonzero((grid.y[:-1]<n)&(grid.y[1:]>s))
    if not len(xs) or not len(ys):return out
    prepare(geometry)
    cells=boxes(grid.x[xs][None,:],grid.y[ys][:,None],grid.x[xs+1][None,:],grid.y[ys+1][:,None])
    full=covers(geometry,cells);touch=intersects(geometry,cells)
    out[np.ix_(ys,xs)]=full.astype('f4')
    for jj,ii in zip(*np.nonzero(touch&~full)):
                j,i=ys[jj],xs[ii];cell=cells[jj,ii]
                area=spherical_polygon_area(geometry.intersection(cell))
                denom=np.deg2rad(grid.x[i+1]-grid.x[i])*(np.sin(np.deg2rad(grid.y[j+1]))-np.sin(np.deg2rad(grid.y[j])))
                out[j,i]=np.clip(area/denom,0,1)
    return out

def spherical_polygon_area(g):
    def ring(coords):
        xy=np.deg2rad(np.asarray(coords));a,b=xy[:-1],xy[1:];dy=b[:,1]-a[:,1]
        mean=np.empty(len(dy));small=np.abs(dy)<1e-12
        mean[small]=np.sin(a[small,1]);mean[~small]=(np.cos(a[~small,1])-np.cos(b[~small,1]))/dy[~small]
        return abs(np.sum((b[:,0]-a[:,0])*mean))
    if g.is_empty:return 0.
    if g.geom_type=='Polygon':return ring(g.exterior.coords)-sum(ring(r.coords) for r in g.interiors)
    if hasattr(g,'geoms'):return sum(spherical_polygon_area(p) for p in g.geoms)
    return 0.

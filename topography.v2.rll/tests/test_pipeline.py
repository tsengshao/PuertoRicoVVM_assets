import json
import ast
import os
import sys
import tempfile
import unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from src.tiling import Grid,tiles,tile_grid,CLASSES
from src.regrid import coarsen,integrate,angular_area,maximum
from src.regions import mask_fraction,Coastline
from src.master import write_surface,read_surface,FIELDS,build_tile,mosaic,warp
from src.derive import aggregate
from src.surface_params import parameters
from src.vvmex_rll import vertical_grid,terrain,cave_correct,export,validate,load_grid,island_interior_water_mask
from shapely.geometry import box,Polygon,mapping
from src.grads import write_ctl
from src.sources import is_dem_key,intersects,geographic_windows,plan,save_json

def fixture(grid):
    data={k:np.zeros(grid.shape,dtype='f4') for k in FIELDS}
    data['source_valid_fraction'][:]=1;data['dem_valid_fraction'][:]=1;data['ocean_fraction'][:]=1
    data['worldcover_fraction']=np.zeros((11,)+grid.shape,dtype='f4');data['worldcover_fraction'][7]=1
    data['worldcover_dominant']=np.full(grid.shape,80,dtype='u1')
    return data

def model_config(nx=8,ny=4,nz=8,halo=3):
    return {'grid':{'horizontal':{'nx':nx,'ny':ny,'n_halo_cells':halo,'geometry':{'kind':'regular_latlon','longitude_bounds_deg':[170,190],'latitude_bounds_deg':[-20,20]},'topology':{'q1':'periodic','q2':'bounded'}},'vertical':{'nz':nz,'type':'default','dz':500,'dz1':500}},'netcdf_reader':{'source_file':'init.nc','variables_to_read':{'2d':['topo','Tg']}}}

class GeographicTests(unittest.TestCase):
    def test_maximum_includes_edge_overlap(self):
        source=Grid(np.array([0.,1.,2.]),np.array([0.,1.]))
        target=Grid(np.array([.9,1.1]),np.array([0.,1.]))
        np.testing.assert_array_equal(maximum(np.array([[100.,400.]]),source,target),400)
        self.assertLessEqual(float(coarsen(np.array([[100.,400.]]),source,target)[0,0]),400)
        seam=Grid(np.array([359.,360.,361.]),np.array([0.,1.]))
        wrapped=Grid(np.array([-.1,.1]),np.array([0.,1.]))
        np.testing.assert_array_equal(maximum(np.array([[1.,2.]]),seam,wrapped),2)
    def test_interior_water_matches_actual_v1(self):
        from scipy import ndimage
        source=Path(__file__).resolve().parents[2]/'topography.v1.puertorico/build_puerto_rico_topography.py'
        node=next(n for n in ast.parse(source.read_text()).body if isinstance(n,ast.FunctionDef) and n.name=='island_interior_water_mask')
        namespace={'np':np,'ndimage':ndimage}
        exec(compile(ast.Module(body=[node],type_ignores=[]),str(source),'exec'),namespace)
        land=np.zeros((21,25),bool);land[3:18,3:22]=1;land[8:11,8:11]=0;land[3:12,17]=0
        expected=namespace['island_interior_water_mask'](land)
        np.testing.assert_array_equal(island_interior_water_mask(land,{'q1':'bounded','q2':'bounded'}),expected)
        self.assertFalse(island_interior_water_mask(np.zeros_like(land),{'q1':'periodic','q2':'periodic'}).any())
    def test_v1_lake_terrain_without_category_changes(self):
        c=model_config(nx=7,ny=7,halo=2);c['grid']['horizontal']['topology']={'q1':'bounded','q2':'bounded'}
        g=Grid.bounds([0,0,7,7],1);d=fixture(g);d['land_fraction'][:]=1;d['elevation_land_mean_m'][:]=1000
        d['land_fraction'][3,3]=0;d['elevation_land_mean_m'][3,3]=0
        t,b,h,q=terrain(d,c,vertical_grid(c['grid']['vertical']),.5,'v1')
        self.assertEqual(t[3,3],3);self.assertEqual(h[3,3],1);self.assertEqual(q['inland_water_terrain_cells'],1)
        self.assertEqual(parameters(d)['sea_land_ice_mask'][3,3],0)
        self.assertEqual(parameters(d)['vegtype'][3,3],17)
    def test_native_source_arbitrary_grid_lake_excluded_from_height(self):
        try:from osgeo import gdal
        except ImportError:self.skipTest('GDAL environment required for native source test')
        gdal.UseExceptions()
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);pixel=1/12000
            native=Grid.bounds([100,0,100.02,.02],nx=240,ny=240)
            lake=((native.lon[None,:]>100.008)&(native.lon[None,:]<100.012)&
                  (native.lat[::-1,None]>.008)&(native.lat[::-1,None]<.012))
            for name,values,dtype in [('wc',np.where(lake,80,10),gdal.GDT_Byte),('dem',np.where(lake,5000,100),gdal.GDT_Float32)]:
                d=gdal.GetDriverByName('GTiff').Create(str(root/(name+'.tif')),240,240,1,dtype)
                d.SetProjection('EPSG:4326');d.SetGeoTransform((100,pixel,0,.02,0,-pixel));d.GetRasterBand(1).WriteArray(values);d=None
            class FakeCoast:
                def ocean_tile(self,bounds):return False
                def raster(self,bounds,nx,ny):
                    q=Grid.bounds(bounds,nx=nx,ny=ny)
                    lake=((q.lon[None,:]>100.008)&(q.lon[None,:]<100.012)&(q.lat[::-1,None]>.008)&(q.lat[::-1,None]<.012))
                    return np.where(lake,2,1).astype('u1')
            target=Grid.bounds([100,0,100.019,.019],nx=3,ny=3)
            d,status=build_tile(target,gdal.Open(str(root/'wc.tif')),gdal.Open(str(root/'dem.tif')),FakeCoast(),pixel)
            np.testing.assert_allclose(d['source_valid_fraction'],1,atol=1e-6)
            np.testing.assert_allclose(d['worldcover_fraction'].sum(axis=0),1,atol=1e-6)
            np.testing.assert_allclose(d['elevation_land_mean_m'],100,atol=1e-3)
            np.testing.assert_allclose(d['elevation_land_max_m'],100,atol=1e-3)
            self.assertGreater(float(d['inland_water_fraction'].max()),0)
            self.assertEqual(status,'observed')
    def test_only_actual_dem(self):
        self.assertTrue(is_dem_key('Copernicus_DSM_COG_30_N00_00_E100_00_DEM/Copernicus_DSM_COG_30_N00_00_E100_00_DEM.tif'))
        self.assertFalse(is_dem_key('Copernicus_DSM_COG_30_N00_00_E100_00_DEM/AUXFILES/Copernicus_DSM_COG_30_N00_00_E100_00_EDM.tif'))
    def test_source_discovery_longitude_windows(self):
        self.assertTrue(intersects([-180,-1,-177,1],[179,-1,-179,1]))
        self.assertTrue(intersects([-69,17,-66,20],[291,17,294,20]))
        self.assertFalse(intersects([0,0,3,3],[357,0,360,3]))
        self.assertEqual(geographic_windows([179,-1,-179,1]),[[179,-1,180,1],[-180,-1,-179,1]])
    def test_coastline_across_dateline(self):
        try:from osgeo import ogr,osr
        except ImportError:self.skipTest('GDAL environment required for coastline test')
        ogr.UseExceptions()
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);folder=root/'GSHHS_shp/f';folder.mkdir(parents=True)
            for level in range(1,5):
                d=ogr.GetDriverByName('ESRI Shapefile').CreateDataSource(str(folder/f'GSHHS_f_L{level}.shp'))
                crs=osr.SpatialReference();crs.ImportFromEPSG(4326)
                layer=d.CreateLayer('coast',crs,ogr.wkbPolygon)
                if level==1:
                    for g in [box(179,0,180,1),box(-180,0,-179,1)]:
                        f=ogr.Feature(layer.GetLayerDefn());f.SetGeometry(ogr.CreateGeometryFromWkb(g.wkb));layer.CreateFeature(f)
                d=None
            coast=Coastline(root,[179,0,181,1])
            self.assertFalse(coast.ocean_tile([180,0,181,1]))
            np.testing.assert_array_equal(coast.raster([179,0,181,1],8,4),np.ones((4,8),dtype='u1'))
    def test_native_raster_windows_across_dateline(self):
        try:from osgeo import gdal
        except ImportError:self.skipTest('GDAL environment required for raster test')
        gdal.UseExceptions()
        with tempfile.TemporaryDirectory() as tmp:
            paths=[]
            for west,height in [(179,100),(-180,200)]:
                p=Path(tmp)/f'{west}.tif';paths.append(p)
                d=gdal.GetDriverByName('GTiff').Create(str(p),8,4,1,gdal.GDT_Float32)
                d.SetProjection('EPSG:4326');d.SetGeoTransform((west,.125,0,1,0,-.25))
                d.GetRasterBand(1).Fill(height);d=None
            src=mosaic(paths)
            expected=np.tile([100,200],(4,1))
            np.testing.assert_array_equal(warp(src,[179.9,0,180.1,1],2,4),expected)
            np.testing.assert_array_equal(warp(src,[-180.1,0,-179.9,1],2,4),expected)
    def test_dem_half_pixel_boundary_requires_source_halo(self):
        try:from osgeo import gdal
        except ImportError:self.skipTest('GDAL environment required for native source test')
        gdal.UseExceptions()
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);cache=root/'cache';(cache/'dem').mkdir(parents=True)
            records=[];pixel=1/1200
            for west in [161,162]:
                name=f'Copernicus_DSM_COG_30_S11_00_E{west}_00_DEM'
                p=cache/'dem'/(name+'.tif')
                d=gdal.GetDriverByName('GTiff').Create(str(p),1200,1200,1,gdal.GDT_Float32)
                d.SetProjection('EPSG:4326');d.SetGeoTransform((west-pixel/2,pixel,0,-10+pixel/2,0,-pixel))
                d.GetRasterBand(1).Fill(150);d=None
                records.append({'kind':'dem','key':name+'/'+name+'.tif','bounds':[west,-11,west+1,-10],
                    'url':'https://fixture.invalid/'+name,'size_bytes':p.stat().st_size,'etag':'fixture','status':'available'})
            save_json(cache/'dem_catalog.json',records)
            config={'region':{'name':'boundary','bounds':[161.995,-10.8,162,-10.795]},
                'storage':{'cache_dir':str(cache),'output_dir':str(root/'out'),'max_download_gb':30},
                'sources':{'kind':'public','datasets':['dem'],'coastline_dir':'unused','dem_buffer_deg':0}}
            target=Grid.bounds(config['region']['bounds'],nx=1,ny=1)
            wc=gdal.GetDriverByName('MEM').Create('',60,60,1,gdal.GDT_Byte)
            wc.SetProjection('EPSG:4326');wc.SetGeoTransform((161.995,1/12000,0,-10.795,0,-1/12000));wc.GetRasterBand(1).Fill(10)
            class FakeCoast:
                def ocean_tile(self,bounds):return False
                def raster(self,bounds,nx,ny):return np.ones((ny,nx),dtype='u1')
            before=plan(config)
            d,_=build_tile(target,wc,mosaic([r['path'] for r in before['sources']]),FakeCoast(),pixel)
            self.assertGreater(float(d['dem_missing_land_fraction'][0,0]),.08)
            config['sources']['dem_buffer_deg']=.01;after=plan(config)
            d,status=build_tile(target,wc,mosaic([r['path'] for r in after['sources']]),FakeCoast(),pixel)
            self.assertEqual(float(d['dem_missing_land_fraction'][0,0]),0)
            np.testing.assert_allclose(d['dem_land_valid_fraction'],1,atol=1e-6)
            self.assertEqual(status,'observed')
    def test_land_smaller_than_dem_pixel_has_native_height_support(self):
        try:from osgeo import gdal
        except ImportError:self.skipTest('GDAL environment required for native source test')
        gdal.UseExceptions()
        wc=gdal.GetDriverByName('MEM').Create('',240,240,1,gdal.GDT_Byte)
        wc.SetProjection('EPSG:4326');wc.SetGeoTransform((100,1/12000,0,.02,0,-1/12000))
        classes=np.full((240,240),80,dtype='u1');classes[91,91]=10
        wc.GetRasterBand(1).WriteArray(classes)
        dem=gdal.GetDriverByName('MEM').Create('',24,24,1,gdal.GDT_Float32)
        dem.SetProjection('EPSG:4326');dem.SetGeoTransform((100,1/1200,0,.02,0,-1/1200))
        dem.GetRasterBand(1).Fill(150)
        class FakeCoast:
            def ocean_tile(self,bounds):return False
            def raster(self,bounds,nx,ny):return np.ones((ny,nx),dtype='u1')
        grid=Grid.bounds([100,0,100.02,.02],.005)
        data,status=build_tile(grid,wc,dem,FakeCoast(),1/1200)
        land=data['land_fraction']>0
        self.assertEqual(int(land.sum()),1)
        np.testing.assert_allclose(data['dem_land_valid_fraction'][land],data['land_fraction'][land],atol=1e-8)
        np.testing.assert_allclose(data['elevation_land_mean_m'][land],150,atol=1e-3)
        self.assertEqual(status,'observed')
        heights=np.full((24,24),150,dtype='f4');heights[9,9]=-9999
        dem.GetRasterBand(1).SetNoDataValue(-9999);dem.GetRasterBand(1).WriteArray(heights)
        missing,status=build_tile(grid,wc,dem,FakeCoast(),1/1200)
        self.assertEqual(status,'source_missing')
        self.assertGreater(float(missing['dem_missing_land_fraction'].sum()),0)
    def test_ctl_surface_dimensions_and_classes(self):
        with tempfile.TemporaryDirectory() as tmp:
            g=Grid.bounds([291,18,291.02,18.02],.005);p=Path(tmp)/'surface.nc'
            write_surface(p,g,fixture(g),{})
            ctl=p.with_suffix('.ctl').read_text()
            self.assertIn('DSET ^surface.nc',ctl)
            self.assertIn('XDEF 4 LINEAR 291.0025',ctl)
            self.assertIn('worldcover_fraction=>treefrac 0 0,y,x',ctl)
            self.assertIn('worldcover_fraction=>mossfrac 0 10,y,x',ctl)
            self.assertIn('elevation_land_mean_m=>elevmean 0 y,x',ctl)
    def test_centers_dateline(self):
        g=Grid.bounds([179,-1,-179,1],.5)
        np.testing.assert_array_equal(g.lon,[179.25,179.75,180.25,180.75])
        self.assertEqual(len(set(g.lon%360)),4)
        self.assertEqual(list(tiles([-1,0,1,3])),[(357,0),(0,0)])
    def test_tile_seam(self):
        a,b=tile_grid(0,0),tile_grid(3,0)
        self.assertEqual(a.x[-1],b.x[0]);self.assertAlmostEqual(b.lon[0]-a.lon[-1],.005)
    def test_constant_arbitrary_edges(self):
        src=Grid.bounds([0,-60,4,60],nx=13,ny=31);dst=Grid.bounds([.12,-55,3.9,58],nx=6,ny=11)
        np.testing.assert_allclose(coarsen(np.ones(src.shape),src,dst),1,atol=1e-13)
    def test_area_conservation(self):
        src=Grid.bounds([0,-60,4,60],nx=12,ny=60);dst=Grid.bounds([0,-60,4,60],nx=3,ny=6)
        field=np.random.default_rng(2).random(src.shape)
        out=coarsen(field,src,dst)
        self.assertAlmostEqual(float(np.sum(field*src.area())/np.sum(out*dst.area())),1,places=12)
    def test_longitude_seam_regrid(self):
        src=Grid.bounds([358,0,362,2],nx=4,ny=2);dst=Grid.bounds([-2,0,2,2],nx=4,ny=2)
        field=np.arange(8).reshape(2,4)
        np.testing.assert_allclose(coarsen(field,src,dst),field)
    def test_fractional_mask_and_lake(self):
        g=Grid.bounds([0,0,2,2],1)
        geom=Polygon([(0,0),(2,0),(2,2),(0,2)],holes=[[(.25,.25),(.75,.25),(.75,.75),(.25,.75)]])
        f=mask_fraction(g,geom)
        self.assertTrue(0<f[0,0]<1);self.assertEqual(f[1,1],1)
    def test_one_cell_island(self):
        g=Grid.bounds([0,0,3,3],1);d=Grid.bounds([0,0,3,3],3)
        island=np.zeros(g.shape);island[1,1]=1
        f=coarsen(island,g,d)
        self.assertTrue(0<float(f[0,0])<.5)
        self.assertAlmostEqual(float((island*g.area()).sum()),float((f*d.area()).sum()),delta=.01)
    def test_cache_reload(self):
        with tempfile.TemporaryDirectory() as tmp:
            g=Grid.bounds([291,18,291.02,18.02],.005);d=fixture(g);p=Path(tmp)/'a.nc'
            write_surface(p,g,d,{});gg,dd=read_surface(p)
            np.testing.assert_array_equal(g.lon,gg.lon)
            for k in d:np.testing.assert_array_equal(d[k],dd[k])
    def test_missing_is_not_ocean(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);g=Grid.bounds([0,0,1,1],.5);d=fixture(g)
            d['source_valid_fraction'][0,0]=0;d['ocean_fraction'][0,0]=0;d['worldcover_fraction'][:,0,0]=0
            write_surface(root/'a.nc',g,d,{})
            (root/'tile_manifest.json').write_text(json.dumps({'tiles':{'a':{'path':'a.nc'}}}))
            config={'storage':{'master_dir':str(root)}}
            with self.assertRaisesRegex(ValueError,'Incomplete'):aggregate(config,g,'native_land')
            ocean=aggregate(config,g,'all_ocean');self.assertTrue(np.all(ocean['ocean_fraction']==1))
    def test_scenario_changes_every_ocean_field(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);g=Grid.bounds([0,0,1,1],.5);d=fixture(g)
            d['land_fraction'][:]=1;d['ocean_fraction'][:]=0;d['dem_land_valid_fraction'][:]=1
            d['worldcover_fraction'][:]=0;d['worldcover_fraction'][0]=1
            d['elevation_land_mean_m'][:]=100;d['elevation_land_max_m'][:]=100;d['slope_land_mean_percent'][:]=35
            write_surface(root/'a.nc',g,d,{})
            (root/'tile_manifest.json').write_text(json.dumps({'tiles':{'a':{'path':'a.nc'}}}))
            mask=root/'selection.geojson';mask.write_text(json.dumps({'type':'FeatureCollection','features':[{'type':'Feature','properties':{},'geometry':mapping(box(0,0,.5,1))}]}))
            config={'storage':{'master_dir':str(root),'cache_dir':str(root/'cache')},'mask_file':str(mask)}
            out=aggregate(config,g,'mc_only');params=parameters(out)
            for name in ['land_fraction','elevation_land_mean_m','elevation_land_max_m','slope_land_mean_percent']:
                np.testing.assert_array_equal(out[name][:,1],0)
            for name,value in [('vegtype',17),('soiltype',14),('slopetype',1),('sea_land_ice_mask',0),('albedo',8),('gvf',0),('lai',0),('shdmax',0),('shdmin',0)]:
                np.testing.assert_array_equal(params[name][:,1],value)
            np.testing.assert_array_equal(out['worldcover_fraction'][7,:,1],1)
            # Reload scenario cache; master itself remains byte-for-byte physical land.
            again=aggregate(config,g,'mc_only')
            np.testing.assert_array_equal(again['land_fraction'],out['land_fraction'])
            _,original=read_surface(root/'a.nc');np.testing.assert_array_equal(original['land_fraction'],1)
    def test_missing_dem_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);g=Grid.bounds([0,0,1,1],.5);d=fixture(g)
            d['land_fraction'][:]=1;d['ocean_fraction'][:]=0;d['dem_missing_land_fraction'][0,0]=.1
            write_surface(root/'a.nc',g,d,{})
            (root/'tile_manifest.json').write_text(json.dumps({'tiles':{'a':{'path':'a.nc'}}}))
            with self.assertRaisesRegex(ValueError,'DEM land'):aggregate({'storage':{'master_dir':str(root)}},g,'native_land')
    def test_global_grid_definitions_are_sparse(self):
        g=Grid.bounds([0,-60,360,60],.005)
        self.assertEqual(g.shape,(24000,72000))
        self.assertLess(g.x.nbytes+g.y.nbytes,1000000)
    def test_categorical_mapping(self):
        g=Grid.bounds([0,0,1,1],1);d=fixture(g);d['worldcover_fraction'][:]=0
        d['worldcover_fraction'][8]=.3;d['worldcover_fraction'][9]=.3;d['worldcover_fraction'][0]=.4
        d['land_fraction'][:]=1
        self.assertEqual(parameters(d)['vegtype'][0,0],11)
    def test_narrow_strait_preserved(self):
        t=np.array([[4,0,4],[4,0,4],[4,0,4]])
        out,qa=cave_correct(t,t>0,{'q1':'periodic','q2':'bounded'})
        np.testing.assert_array_equal(out[:,1],0)
    def test_periodic_bounded_caves(self):
        t=np.array([[5,5,5],[2,5,5],[5,5,5]])
        a,_=cave_correct(t,t>0,{'q1':'bounded','q2':'bounded'})
        b,_=cave_correct(t,t>0,{'q1':'periodic','q2':'bounded'})
        self.assertEqual(a[1,0],2);self.assertEqual(b[1,0],5)
    def test_vertical_and_halo(self):
        c=model_config();g=Grid.bounds([0,0,3,1],nx=3,ny=1);d=fixture(g)
        d['land_fraction'][:]=[0,1,1];d['elevation_land_mean_m'][:]=[0,100,800]
        z=vertical_grid(c['grid']['vertical']);t,b,h,q=terrain(d,c,z,.5)
        np.testing.assert_array_equal(t,[[0,3,4]])
        np.testing.assert_array_equal(b,[[1,1,2]])
        np.testing.assert_array_equal(h,[[0,.5,1.]])
    def test_schema_and_mask(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);c=model_config();p=root/'c.json';p.write_text(json.dumps(c))
            _,g,_=load_grid(p);d=fixture(g);out=root/'init.nc'
            export(out,p,d)
            self.assertTrue(validate(out,p)['schema_passed'])
            from netCDF4 import Dataset
            with Dataset(out) as nc:
                np.testing.assert_array_equal(nc['mask'][0],0)
                np.testing.assert_array_equal(nc['mask'][1:],1)
    def test_unknown_tracer_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            c=model_config();c['dynamics']={'tracers':{'dust':{'enable':True}}}
            p=Path(tmp)/'c.json';p.write_text(json.dumps(c))
            with self.assertRaisesRegex(ValueError,'tracer'):load_grid(p)
    def test_rcemip_grid(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'z.txt';p.write_text('height\n100\n300\n600\n')
            z=vertical_grid({'nz':5,'dz':500,'type':'rcemip','rcemip_grid_data_path':'z.txt'},Path(tmp))
            np.testing.assert_array_equal(z,[0,100,300,600,900])

if __name__=='__main__':unittest.main()

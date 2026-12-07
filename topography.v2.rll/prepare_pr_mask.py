"""Select all PR GSHHG island components; keep raw sources unchanged."""
import json
from pathlib import Path
from osgeo import ogr
from shapely.geometry import box,shape,mapping
from shapely.ops import unary_union
from shapely import make_valid
from src.sources import save_json

def main():
    root=Path(__file__).parent;source=root/'data/cache/gshhg/GSHHS_shp/f/GSHHS_f_L1.shp'
    # PR's Culebra/Culebrita group lies west of -65.15; Savana and western
    # St Thomas cays are USVI and must not be included by a -65 degree cutoff.
    ds=ogr.Open(str(source));layer=ds.GetLayer();aoi=box(-68,17,-65.15,19)
    layer.SetSpatialFilterRect(-68,17,-65.15,19);selected=[];records=[]
    for f in layer:
        g=shape(json.loads(f.GetGeometryRef().ExportToJson()))
        if not g.is_valid:g=make_valid(g)
        if aoi.covers(g.representative_point()):
            selected.append(g);records.append({'gshhg_id':f.items().get('id',f.GetFID()),'bounds':list(g.bounds)})
    if not selected:raise ValueError('PR selection is empty')
    geometry=unary_union(selected).buffer(.008,quad_segs=2).simplify(.0001,preserve_topology=True)
    save_json(root/'masks/puerto_rico.geojson',{'type':'FeatureCollection','features':[{'type':'Feature','properties':{
        'version':2,'source':'GSHHG 2.3.7 full L1','policy':'PR island components with representative points inside [-68,-65.15]E, [17,19]N; exclude western USVI cays',
        'eligibility_buffer_deg':.008,'includes':'Puerto Rico, Mona, Desecheo, Vieques, Culebra and associated small islands'},'geometry':mapping(geometry)}]})
    save_json(root/'masks/puerto_rico_selection.json',{'version':2,'selected_components':records,'main_island_only':False,'excluded':'Hispaniola and US/British Virgin Islands, including Savana and western St Thomas cays',
        'reference_usvi':'https://prd-tnm.s3.amazonaws.com/StagedProducts/Maps/USTopo/PDF/VI/VI_Savana_Passage_20130904_TM_geo.pdf'})
    print('PR components selected:',len(selected),flush=True)

if __name__=='__main__':main()

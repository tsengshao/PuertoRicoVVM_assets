"""Build a tracked selection from GSHHG L1 islands, with explicit continent rules.

The download rectangle is never itself used as the MC land mask. Run after
fetch-coastline; review masks/maritime_continent_selection.json before changing
the geographic policy. GSHHG remains the physical coastline in the master.
"""
import json
from pathlib import Path
from osgeo import ogr
from shapely.geometry import shape,box,mapping,Polygon
from shapely.ops import unary_union
from shapely import make_valid
from src.sources import save_json,sha256

def candidate_geometry():
    return Polygon([(95,-12.5),(131,-12.5),(131,-10),(140.5,-10),
                    (140.5,-9.4),(142,-9.4),(142,-10.2),(144,-10.2),
                    (144,-11.5),(162,-11.5),(162,22),(117,22),(117,15),
                    (105,15),(105,8),(95,8),(95,-12.5)])

def rounded(v):
    if isinstance(v,float):return round(v,6)
    if isinstance(v,(list,tuple)):return [rounded(x) for x in v]
    if isinstance(v,dict):return {k:rounded(x) for k,x in v.items()}
    return v

def main():
    root=Path(__file__).parent
    source=root/'data/cache/gshhg/GSHHS_shp/f/GSHHS_f_L1.shp'
    ds=ogr.Open(str(source))
    if ds is None:raise FileNotFoundError(source)
    layer=ds.GetLayer();layer.SetSpatialFilterRect(90,-15,162,27)
    # These coordinates clip Asia south of 8N and exclude Cape York/Torres
    # mainland-facing islands. They are policy cuts, not coastlines.
    candidate=candidate_geometry()
    chosen=[];rejected=[];geoms=[]
    print('Select MC components from GSHHG L1',flush=True)
    for count,f in enumerate(layer):
        if count%1000==0:print('Examined components:',count,flush=True)
        g=shape(json.loads(f.GetGeometryRef().ExportToJson()))
        if not g.is_valid:g=make_valid(g)
        properties=f.items();point=g.representative_point()
        # Eurasia and Australia are never selected as entire components.
        w,s,e,n=g.bounds;continent=e-w>60 or (s<-25 and e-w>20)
        if continent:
            if n>40:
                part=g.intersection(box(98,-2,105,8))
                if not part.is_empty:
                    geoms.append(part);chosen.append({'gshhg_id':properties.get('id',f.GetFID()),'selection':'Malay Peninsula south of 8N','bounds':list(part.bounds)})
            continue
        # User approved exclusion on 2026-10-14: this 0.045 km² WVS sandbar
        # has no WorldCover classification and GLO-90 is uniformly sea-level.
        excluded=(str(properties.get('id'))=='134807'
                  or box(129.8,-12.3,132,-10.8).covers(point)
                  or box(96,-13,98,-10).covers(point)
                  or box(105,-11.5,107,-9.5).covers(point)
                  or (point.x>=129 and point.y>2)
                  or (point.x>=133 and point.y>=0))
        if candidate.covers(point) and not excluded:
            part=g.intersection(candidate)
            if part.is_empty:continue
            geoms.append(part);chosen.append({'gshhg_id':properties.get('id',f.GetFID()),'bounds':list(g.bounds),'area_deg2':g.area})
        else:rejected.append({'gshhg_id':properties.get('id',f.GetFID()),'bounds':list(g.bounds)})
    if not geoms:raise ValueError('No MC islands selected')
    print('Merge selected components:',len(geoms),flush=True)
    physical=unary_union([g.simplify(.0002,preserve_topology=True) for g in geoms])
    # Eligibility halo includes complete 0.005° cells touching selected islands;
    # actual physical land/ocean fractions still come from WC + GSHHG master.
    print('Build buffered cell eligibility geometry',flush=True)
    eligible=physical.buffer(.008,quad_segs=2).simplify(.0002,preserve_topology=True)
    # Round before policy clipping so updates of an existing tracked mask and
    # fresh GSHHG regeneration produce the same geometry. Eligibility buffers
    # must not extend beyond the explicit candidate/source domain.
    eligible=shape(rounded(mapping(eligible))).intersection(candidate)
    geojson={'type':'FeatureCollection','name':'MC selection v1',
              'features':[{'type':'Feature','properties':{'version':1,'source':'GSHHG 2.3.7 full L1',
              'eligibility_buffer_deg':.008,'eligibility_clipped_to_candidate':True,'mainland_asia_cutoff_north_deg':8,'policy':'See maritime_continent_selection.json'},'geometry':mapping(eligible)}]}
    (root/'masks/maritime_continent.geojson').write_text(json.dumps(rounded(geojson),separators=(',',':'))+'\n')
    save_json(root/'masks/maritime_continent_selection.json',{
        'version':1,'source_sha256':sha256(source),'selected_components':chosen,'rejected_components':rejected,
        'inclusions':['Sumatra','Java','Borneo','Sulawesi','Lesser Sunda Islands','Philippines south of 22N','New Guinea','nearby small islands within candidate geometry','Malay Peninsula south of 8N'],
        'exclusions':['Australian mainland','Tiwi Islands','Cocos (Keeling) Islands','Christmas Island','Micronesia and Mariana Islands (east of 129E north of 2N, or east of 133E north of the equator)','Cape York-facing Torres Strait islands south of policy boundary','continental Asia north of 8N','Taiwan','Hainan','Andaman and Nicobar Islands west of 95E','Africa','Americas'],
        'review_items':['8N Malay Peninsula cutoff is provisional and reviewable','Torres Strait small-island membership is a geographic policy, not a sovereignty claim','South China Sea and offshore small islands within candidate polygon are included'],
        'eligibility_buffer_deg':.008,'simplification_deg':.0002,
        'eligibility_clipped_to_candidate':True,
        'unsupported_component_exclusions':[{'gshhg_id':'134807','bounds':[121.555417,10.702944,121.557056,10.705417],
            'gshhg_area_km2':.044843574159,'reason':'WorldCover 2021 NoData; native GLO-90 values all 0 m',
            'decision':'User explicitly approved exclusion from mc_only on 2026-10-14; physical master preserves unknown support'}],
        'notes':'Buffered eligibility polygons prevent multiplying tiny-island master fractions by their own land fraction a second time; physical coastline remains unbuffered. Selected components and inclusion policy are version controlled.'})
    print('Selected GSHHG components:',len(chosen),'mask bytes:',(root/'masks/maritime_continent.geojson').stat().st_size)

if __name__=='__main__':main()

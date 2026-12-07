"""Fetch small public catalogs and GSHHG; no raster transfer in this step."""
import sys, zipfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
from src.sources import catalog,download,GSHHG_URL,save_json
cache=Path(__file__).parent/'data/cache'
if '--worldcover-only' in sys.argv:
 rows=catalog('worldcover',cache);print('worldcover',len(rows),flush=True)
 sys.exit(0)
if '--coastline-only' not in sys.argv:
 for kind in ('dem','worldcover'):
  rows=catalog(kind,cache);print(kind,len(rows),flush=True)
record={'url':GSHHG_URL,'path':str(cache/'gshhg-shp-2.3.7.zip')}
print('GSHHG fetch',flush=True)
info=download(record)
with zipfile.ZipFile(record['path']) as z:
 for name in z.namelist():
  if name.startswith('GSHHS_shp/f/') or name.lower().endswith(('.txt','.pdf')):
   destination=cache/'gshhg'/name
   destination.parent.mkdir(parents=True,exist_ok=True)
   with z.open(name) as source, destination.open('wb') as target:
    import shutil
    shutil.copyfileobj(source,target)
print('GSHHG verified',info,flush=True)

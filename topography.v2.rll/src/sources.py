"""Anonymous bounded acquisition with verified resumable files and manifests."""
import hashlib
import os
import threading
import json
import re
import shutil
import time
import urllib.request
import urllib.parse
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor,as_completed
from datetime import datetime, timezone
from pathlib import Path

ENDPOINTS={'dem':'https://copernicus-dem-90m.s3.amazonaws.com',
           'worldcover':'https://esa-worldcover.s3.eu-central-1.amazonaws.com'}
GSHHG_URL='https://www.soest.hawaii.edu/pwessel/gshhg/gshhg-shp-2.3.7.zip'

def sha256(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()

def save_json(path, value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name(path.name+f'.{os.getpid()}.{threading.get_ident()}.part')
    tmp.write_text(json.dumps(value,indent=2)+'\n');tmp.replace(path)

def request(url,headers=None):
    for attempt in range(4):
        try:return urllib.request.urlopen(urllib.request.Request(url,headers=headers or {}),timeout=60)
        except Exception as exc:
            print(f'HTTP retry {attempt+1}: {url[:100]}: {exc}',flush=True)
            if attempt==3:raise
            time.sleep(2**attempt)

def catalog(kind,cache, endpoint=None):
    path=Path(cache)/f'{kind}_catalog.json'
    if path.exists():
        entries=json.loads(path.read_text())
        if kind=='dem':
            filtered=[r for r in entries if is_dem_key(r['key'])]
            if len(filtered)!=len(entries):save_json(path,filtered)
            entries=filtered
        return entries
    endpoint=endpoint or ENDPOINTS[kind]
    prefix='' if kind=='dem' else 'v200/2021/map/'
    token=None;entries=[];ns={'s':'http://s3.amazonaws.com/doc/2006-03-01/'}
    while True:
        query={'list-type':'2','prefix':prefix,'max-keys':'1000'}
        if token:query['continuation-token']=token
        with request(endpoint+'/?'+urllib.parse.urlencode(query)) as r:root=ET.fromstring(r.read())
        for node in root.findall('s:Contents',ns):
            key=node.findtext('s:Key',namespaces=ns)
            if not key.endswith('.tif'):continue
            if kind=='dem':
                if not is_dem_key(key):continue
                match=re.search(r'_([NS])(\d{2})_00_([EW])(\d{3})_00_DEM',key)
                if not match:continue
                a,b,c,d=match.groups();lat=int(b)*(1 if a=='N' else -1);lon=int(d)*(1 if c=='E' else -1);size=1
            else:
                match=re.search(r'_([NS])(\d{2})([EW])(\d{3})_Map',key)
                if not match:continue
                a,b,c,d=match.groups();lat=int(b)*(1 if a=='N' else -1);lon=int(d)*(1 if c=='E' else -1);size=3
            entries.append({'kind':kind,'key':key,'url':endpoint+'/'+key,'bounds':[lon,lat,lon+size,lat+size],
                            'size_bytes':int(node.findtext('s:Size',namespaces=ns)),
                            'etag':node.findtext('s:ETag',namespaces=ns).strip('"'),'status':'available'})
        token=root.findtext('s:NextContinuationToken',namespaces=ns)
        print(f'{kind} catalog: {len(entries)} raster objects',flush=True)
        if not token:break
    if not entries:raise ValueError(f'Empty {kind} catalog: {endpoint}')
    save_json(path,entries);return entries

def is_dem_key(key):
    parts=key.split('/')
    return len(parts)==2 and parts[1]==parts[0]+'.tif' and parts[0].endswith('_DEM')

def intersects(a,b):
    if a[1]>=b[3] or a[3]<=b[1]:return False
    aw,ae=a[0],a[2];bw,be=b[0],b[2]
    if ae<=aw:ae+=360
    if be<=bw:be+=360
    return any(aw+shift<be and ae+shift>bw for shift in (-720,-360,0,360,720))

def geographic_windows(bounds):
    """Equivalent non-wrapping source windows in -180..180 longitude."""
    w,s,e,n=bounds
    if e<=w:e+=360
    width=e-w
    if width>=360:return [[-180,s,180,n]]
    w=(w+180)%360-180;e=w+width
    if e<=180:return [[w,s,e,n]]
    return [[w,s,180,n],[-180,s,e-360,n]]

def manifest_path(config):
    datasets=config['sources'].get('datasets')
    name='source_manifest'+('_'+'_'.join(datasets) if datasets else '')+'.json'
    return Path(config['storage']['output_dir'])/name

def plan(config):
    storage=config['storage'];cache=storage['cache_dir'];bounds=config['region']['bounds']
    records=[]
    if config['sources']['kind']=='local':
        local_cache=Path(cache)/'local_source_checksums.json'
        checksums=json.loads(local_cache.read_text()) if local_cache.exists() else {}
        for kind in ('dem','worldcover'):
            for value in config['sources'][kind]:
                p=Path(value)
                checksum=None
                if p.is_file():
                    fingerprint=[p.stat().st_size,p.stat().st_mtime_ns]
                    info=checksums.get(str(p),{})
                    if info.get('fingerprint')!=fingerprint:
                        info={'fingerprint':fingerprint,'sha256':sha256(p)};checksums[str(p)]=info
                    checksum=info['sha256']
                records.append({'kind':kind,'path':str(p),'status':'local' if p.is_file() else 'missing',
                                'size_bytes':p.stat().st_size if p.exists() else 0,'sha256':checksum})
        save_json(local_cache,checksums)
    elif config['sources']['kind']=='fixed_rasters':
        for kind,source in config['sources']['rasters'].items():
            path=Path(cache)/Path(urllib.parse.urlsplit(source['url']).path).name
            record={**source,'kind':kind,'path':str(path),'status':'available'}
            sidecar=path.with_suffix('.verified.json')
            if path.is_file() and sidecar.is_file() and path.stat().st_size==source['size_bytes']:
                info=json.loads(sidecar.read_text())
                if info.get('url')==source['url']:
                    record.update(status='cached',sha256=info['sha256'])
            records.append(record)
    else:
        for kind in config['sources'].get('datasets',['dem','worldcover']):
            buffer=config['sources'].get('dem_buffer_deg',.01) if kind=='dem' else 0
            if not 0<=buffer<=1:raise ValueError('dem_buffer_deg must be within 0..1')
            w,s,e,n=bounds
            if e<=w:e+=360
            search=[w-buffer,s-buffer,e+buffer,n+buffer]
            for record in catalog(kind,cache,config['sources'].get(kind+'_endpoint')):
                if intersects(record['bounds'],search):
                    record=dict(record);record['path']=str(Path(cache)/kind/Path(record['key']).name)
                    p=Path(record['path']);sidecar=p.with_suffix('.verified.json')
                    if p.exists() and sidecar.exists() and p.stat().st_size==record['size_bytes']:
                        info=json.loads(sidecar.read_text())
                        if info.get('etag')==record['etag']:record['status']='cached';record['sha256']=info['sha256']
                    records.append(record)
    total=sum(x['size_bytes'] for x in records if x['status']=='available')
    result={'created_utc':datetime.now(timezone.utc).isoformat(),'region':config['region'],
            'download_bytes':total,'max_download_gb':storage['max_download_gb'],
            'free_bytes':shutil.disk_usage(Path(cache).parent).free,'sources':records}
    if 'coastline_dir' in config['sources']:
        result['coastline']=str(config['sources']['coastline_dir'])
    save_json(manifest_path(config),result)
    return result

def download(record,force=False):
    path=Path(record['path']);path.parent.mkdir(parents=True,exist_ok=True)
    if path.exists() and not force:
        sidecar=path.with_suffix('.verified.json')
        if sidecar.exists():
            info=json.loads(sidecar.read_text())
            if (info.get('url')==record['url'] and path.stat().st_size==info['size_bytes']
                    and info['size_bytes']==record.get('size_bytes',info['size_bytes'])
                    and sha256(path)==info['sha256']):
                return info
        raise ValueError(f'Unverified existing file {path}; inspect it or use --force')
    partial=path.with_suffix(path.suffix+'.part');offset=partial.stat().st_size if partial.exists() else 0
    headers={'Range':f'bytes={offset}-'} if offset else {}
    with request(record['url'],headers) as response:
        append=offset>0 and response.status==206
        etag=response.headers.get('ETag','').strip('"')
        if record.get('etag') and etag and etag!=record['etag']:raise ValueError('Remote ETag changed; regenerate catalog/plan')
        with partial.open('ab' if append else 'wb') as f:
            shutil.copyfileobj(response,f,8*1024*1024)
    size=partial.stat().st_size
    if record.get('size_bytes') and size!=record['size_bytes']:raise ValueError(f'Incomplete download: {path}')
    info={'size_bytes':size,'sha256':sha256(partial),'etag':etag,'url':record['url']}
    partial.replace(path);save_json(path.with_suffix('.verified.json'),info);return info

def fetch(config,force=False):
    report=plan(config)
    if report['download_bytes']>config['storage']['max_download_gb']*1e9:
        raise ValueError(f"Download safety limit exceeded: {report['download_bytes']/1e9:.2f} GB; inspect plan and raise max_download_gb explicitly")
    if report['download_bytes']*1.2>report['free_bytes']:raise ValueError('Insufficient free disk for download')
    pending=[]
    for r in report['sources']:
        if r['status']=='missing':raise FileNotFoundError(r['path'])
        if r['status'] in ('available','cached'):pending.append(r)
    workers=int(config['sources'].get('parallel_downloads',8))
    if not 1<=workers<=16:raise ValueError('parallel_downloads must be 1..16')
    errors=[];completed=0
    print(f"Download plan: {len(pending)} files, {report['download_bytes']/1e9:.3f} GB, {workers} bounded workers",flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs={pool.submit(download,r,force):r for r in pending}
        for job in as_completed(jobs):
            r=jobs[job]
            try:r.update(job.result());r['status']='verified';completed+=1
            except Exception as exc:r['status']='failed';r['error']=str(exc);errors.append(r)
            print(f"fetch {completed}/{len(pending)} ({r['status']}): {r.get('key',r['path'])}",flush=True)
            save_json(manifest_path(config),report)
    if errors:raise RuntimeError(f'{len(errors)} download failures; see source_manifest.json and rerun fetch to resume')
    return report

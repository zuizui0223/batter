"""Source-only audit for ray reconstruction, no vegetation free-volume inference."""
import json,hashlib,re,io
from pathlib import Path
import numpy as np
import requests,laspy
HERE=Path(__file__).resolve().parent
OUT=HERE/'ray_source_output';OUT.mkdir(exist_ok=True)
BASE='https://dap.ceda.ac.uk/neodc/forestscan/data/french_guiana/nourages/ALS-Nouragues-2019-PerPlot/'
r={'status':'START','limits':['GPS time, return order and flight trajectory are prerequisites, not a proof of ray co-registration.','Do not identify absent returns with open air; between-return paths need a transmission model.','Do not resolve EPSG:2971 versus 2972 from header alone.']}
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def ranges(url):
    with requests.get(url,headers={'Range':'bytes=0-65535','Accept-Encoding':'identity'},stream=True,timeout=(20,45)) as s:
        cr=s.headers.get('Content-Range','')
        if s.status_code!=206 or not re.fullmatch(r'bytes 0-\d+/\d+',cr):raise ValueError('range not honored')
        total=int(cr.split('/')[-1]);b=s.raw.read(min(65536,total))
    with requests.get(url,headers={'Range':f'bytes={max(0,total-65536)}-{total-1}','Accept-Encoding':'identity'},stream=True,timeout=(20,45)) as s:
        if s.status_code!=206:raise ValueError('end range not honored')
        e=s.raw.read(min(65536,total))
    def decode(q):
        for enc in ('utf-8-sig','cp1252'):
            try:return q.decode(enc)
            except UnicodeDecodeError:pass
        raise UnicodeError('unknown encoding')
    t=decode(b);u=decode(e)
    return {'bytes':total,'start_sha256':hashlib.sha256(b).hexdigest(),'end_sha256':hashlib.sha256(e).hexdigest(),'start_lines':t.splitlines()[:8],'end_lines':u.splitlines()[-5:]}
for name in ['Trajectos_Nouragues_2019.txt','00README_catalogue_and_licence.txt']:
    try:r[name]=ranges(BASE+name)
    except Exception as e:r[name]={'status':'STOP','error':type(e).__name__+': '+str(e)[:220]}
try:
    # Exactly one already processed source tile; not a new spatial candidate.
    name='313750_446500.laz'
    p=OUT/name
    with requests.get(BASE+'nouragues/'+name,stream=True,timeout=(30,90)) as q:
        q.raise_for_status();size=0
        with p.open('wb') as f:
            for b in q.iter_content(1024*1024):
                size+=len(b)
                if size>50_000_000:raise ValueError('tile budget')
                f.write(b)
    assert sha(p)=='5a1f6288737edfefafda4214e4c6fe31b85af2fa7b250acaa6324c5a128e2190'
    with laspy.open(p) as f:
        h=f.header
        s={'point_count':int(h.point_count),'point_format':int(h.point_format.id),'global_encoding':int(h.global_encoding.value),'gps_time_type':str(h.global_encoding.gps_time_type),'crs':str(h.parse_crs()),'vlrs':[{'user_id':v.user_id,'record_id':v.record_id,'description':v.description} for v in h.vlrs]}
        tmin=float('inf');tmax=-float('inf');total=0;first=0;bad=0;last=0;by={}
        for a in f.chunk_iterator(400000):
            t=np.asarray(a.gps_time,float);n=np.asarray(a.number_of_returns,int);k=np.asarray(a.return_number,int);src=np.asarray(a.point_source_id,int)
            tmin=min(tmin,float(t.min()));tmax=max(tmax,float(t.max()));total+=len(t);bad+=int(((k<1)|(n<1)|(k>n)|~np.isfinite(t)).sum());first+=int((k==1).sum());last+=int((k==n).sum())
            for v in np.unique(src):
                z=t[src==v];d=by.setdefault(str(int(v)),[0,float('inf'),-float('inf')]);d[0]+=len(z);d[1]=min(d[1],float(z.min()));d[2]=max(d[2],float(z.max()))
        assert total==h.point_count
        s.update(gps_min=tmin,gps_max=tmax,invalid_time_or_order=bad,first_returns=first,last_returns=last,point_source_time_ranges=by)
        r['tile']=s
    p.unlink()
    r['status']='RAY_METADATA_SCREEN_COMPLETE'
except Exception as e:r.update(status='TILE_OR_SCHEMA_STOP',error=type(e).__name__+': '+str(e)[:250])
(OUT/'receipt.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
print('RAY_SOURCE '+json.dumps(r,allow_nan=False),flush=True)

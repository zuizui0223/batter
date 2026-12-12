"""Independent readback + observed-return geometry (NOT measured free air).
Four locality/CRS hypotheses; no bat outcome used or true tower assignment."""
from pathlib import Path
import hashlib,json,math,io,zipfile,re
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import requests
from urllib.parse import quote,urljoin
import geopandas as gpd
HERE=Path(__file__).resolve().parent
OUT=HERE/'return_geometry_output';OUT.mkdir(exist_ok=True)
BASE='https://datadryad.org'
R={'status':'START','limits':['Distances to observed vegetation returns overestimate clearance to all true vegetation, not observed free air.','Voxel without a return is unknown, not empty; no connectivity inference.','Four locality/CRS hypotheses are not four independent forests or exact tower locations.','Normalized artifact contains float32 points; near bin edges may differ slightly from original float64.','Fixed thinning matches retained record count, not scan geometry or probability of detection.'],'sites':{},'control_source':{}}
def save():
    (OUT/'receipt.json').write_text(json.dumps(R,indent=2,allow_nan=False)+'\n')
    print('RETURN_GEOMETRY '+json.dumps(R,allow_nan=False),flush=True)
def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def get(u,cap=80_000_000):
    with requests.get(u,headers={'User-Agent':'Academic source provenance audit','Accept':'*/*'},stream=True,timeout=(20,60)) as q:
        q.raise_for_status();b=bytearray()
        for x in q.iter_content(65536):
            b.extend(x)
            if len(b)>cap:raise ValueError('download cap')
        return bytes(b)
def dryad():
    doi='10.5061/dryad.175cv'
    s={'doi':doi};R['control_source']=s
    meta=json.loads(get(BASE+'/api/v2/datasets/doi%3A'+quote(doi,safe=''),3_000_000))
    assert 'forest mapping' in meta['title'].lower()
    def href(x,k):return urljoin(BASE,x['_links'][k]['href'])
    versions=json.loads(get(href(meta,'stash:versions'),5_000_000))['_embedded']['stash:versions']
    v=max([x for x in versions if x.get('publicationDate')],key=lambda x:int(x['versionNumber']))
    files=json.loads(get(href(v,'stash:files'),5_000_000))['_embedded']['stash:files']
    s['version']=v['versionNumber'];s['manifest']=[{k:f.get(k) for k in ('path','size','digest','digestType')} for f in files]
    s['status']='MANIFEST_READY';save()
    assert sum(int(f['size']) for f in files)<=65_000_000,'archive budget'
    b=get(href(v,'stash:download'))
    dst=OUT/'control';dst.mkdir(exist_ok=True)
    def unpack(z,target,depth=0):
        assert depth<=2 and z.testzip() is None
        assert sum(f.file_size for f in z.infolist())<180_000_000
        for info in z.infolist():
            if info.is_dir():continue
            n=Path(info.filename).name
            if n.lower().endswith('.zip'):
                d=target/Path(n).stem;d.mkdir(exist_ok=True)
                with zipfile.ZipFile(io.BytesIO(z.read(info))) as nested:unpack(nested,d,depth+1)
            elif Path(n).suffix.lower() in {'.shp','.shx','.dbf','.prj','.cpg','.tif','.tiff','.asc','.tfw','.txt','.csv','.pdf'}:
                p=target/n
                if p.exists():raise ValueError('duplicate filename: '+n)
                p.write_bytes(z.read(info))
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        for f in files:
            names=[n for n in z.namelist() if n==f['path'] or n.endswith('/'+f['path'])]
            assert len(names)==1,(f['path'],names)
            bb=z.read(names[0])
            assert len(bb)==int(f['size'])
            if f.get('digest'):assert hashlib.new(f['digestType'].replace('-','').lower(),bb).hexdigest()==f['digest'].lower()
        unpack(z,dst)
    s['archive_sha256']=hashlib.sha256(b).hexdigest()
    layers=[]
    for p in sorted(dst.rglob('*.shp')):
        d=gpd.read_file(p)
        if d.crs is None:bounds=None
        else:bounds=d.to_crs(4326).total_bounds.tolist()
        layers.append({'name':str(p.relative_to(dst)),'n':len(d),'crs':str(d.crs),'geometry_types':d.geom_type.value_counts().to_dict(),'columns':list(d.columns),'wgs84_bounds':bounds})
    s['layers']=layers;s['rasters']=[str(p.relative_to(dst)) for p in dst.rglob('*') if p.suffix.lower() in {'.tif','.tiff','.asc'}]
    s['status']='CONTROL_SOURCE_VERIFIED'
try:dryad()
except Exception as e:R['control_source'].update(status='SOURCE_OR_SCHEMA_STOP',error=type(e).__name__+': '+str(e)[:300])
# independently verify exact npz hashes + histogram reconstruction.
prior=Path('prior');j=json.loads((prior/'receipt.json').read_text())
assert j['status']=='DUAL_CRS_LOCALITY_PROCESSING_COMPLETE' and len(j['sites'])==4
# probe 1m voxel centres on a 2m XY lattice, at five heights per 5m band.
# radius80 is interior margin; nearest return distances capped at 10m.
xy=np.arange(-79,80,2,dtype=float)
xx,yy=np.meshgrid(xy,xy);ok=xx*xx+yy*yy<=80**2
xy=np.column_stack([xx[ok],yy[ok]])
z=np.arange(.5,55,1.0)
grid=np.column_stack([np.tile(xy,(len(z),1)),np.repeat(z,len(xy))])
assert len(grid)==len(z)*len(xy)
def geom(arr):
    t=cKDTree(arr[:,:3].astype(float))
    dist=t.query(grid,k=1,distance_upper_bound=10,workers=2)[0].reshape(len(z),len(xy))
    dist=np.minimum(dist,10)
    out=[]
    for lo in range(0,55,5):
        d=dist[(z>=lo)&(z<lo+5)].ravel()
        out.append({'z_low':lo,'z_high':lo+5,'median_distance_to_return_m_capped10':float(np.median(d)),'fraction_with_return_within_0p5m':float(np.mean(d<=.5)),'fraction_with_return_within_1m':float(np.mean(d<=1)),'fraction_with_no_return_within_2m':float(np.mean(d>2))})
    return out
try:
    all_arrays=[]
    for name,s in j['sites'].items():
        p=prior/(name+'_normalized_returns.npz')
        assert sha(p)==s['normalized_return_artifact_sha256']
        with np.load(p,allow_pickle=False) as a:
            assert list(a['columns'])==['east_offset_m','north_offset_m','height_above_ground_m','classification','return_number']
            pts=a['points'].copy()
        assert len(pts)==s['vegetation_returns'] and np.isfinite(pts).all()
        assert np.max(np.hypot(pts[:,0],pts[:,1]))<=100.001
        assert (pts[:,2]>0).all() and (pts[:,2]<=100).all()
        hist=np.histogram(pts[:,2],bins=np.arange(0,105,5))[0]
        previous=np.array([x['returns'] for x in s['return_profile_5m']])
        first=pts[pts[:,4]==1,2]
        h98=float(np.quantile(first.astype(float),.98))
        assert len(first)==s['first_vegetation_returns']
        # Differences due to float32 rounding at exact bin edges are bounded.
        diff=int(np.abs(hist-previous).sum())
        assert diff<=100 and abs(h98-s['first_return_H98_m'])<.0001
        rec={'status':'ARTIFACT_REPLAY_OK','return_count':len(pts),'histogram_abs_difference':diff,'first_return_H98_m':h98,'H98_abs_difference_m':abs(h98-s['first_return_H98_m']),'profiles':[]}
        R['sites'][name]=rec
        for label,n in [('all',len(pts)),('fixed1000000_seed20261212',1000000),('fixed1000000_seed20261213',1000000)]:
            if n>len(pts):raise ValueError('insufficient equal-record support')
            p=pts if label=='all' else pts[np.random.default_rng(int(label[-8:])).choice(len(pts),n,replace=False)]
            g=geom(p);rec['profiles'].append({'sampling':label,'n':len(p),'bands':g})
            all_arrays.extend(dict(site=name,sampling=label,**x) for x in g)
        del pts
        save()
    pd.DataFrame(all_arrays).to_csv(OUT/'observed_return_geometry.csv',index=False)
    R['status']='OBSERVED_RETURN_GEOMETRY_COMPLETE';save()
except Exception as e:R.update(status='RETURN_REPLAY_STOP',error=type(e).__name__+': '+str(e)[:300]);save();raise

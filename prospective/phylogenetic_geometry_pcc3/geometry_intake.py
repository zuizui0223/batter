"""Source-only CHMv2 canopy surface windows; no bat outcomes loaded."""
from pathlib import Path
import json,math,hashlib,concurrent.futures
import numpy as np,pandas as pd,requests
import rasterio
from rasterio.merge import merge
from rasterio.warp import reproject,Resampling
from rasterio.transform import from_bounds
from rasterio.crs import CRS
from rasterio.errors import RasterioIOError
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
COORD=ROOT/'prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/sdm_forest_inputs.csv'
BASE='https://dataforgood-fb-data.s3.amazonaws.com/forests/v2/global/dinov3_global_chm_v2_ml3/chm/'
M=20037508.342789244
N=1024
EXT={'Pinkaiti','Rio_Itaya','Madre_Selva','Mocoa','Caparu'}
CRS3857=CRS.from_epsg(3857)

def quad(x,y):
    return ''.join(str(((x>>k)&1)+2*((y>>k)&1)) for k in range(9,-1,-1))
def extent(x,y):
    w=2*M/N
    return (-M+x*w,M-(y+1)*w,-M+(x+1)*w,M-y*w)
def keys(bounds):
    a,b,c,d=bounds;w=2*M/N
    return [(quad(x,y),extent(x,y)) for y in range(max(0,math.floor((M-d)/w)),min(N-1,math.floor((M-b)/w))+1) for x in range(max(0,math.floor((a+M)/w)),min(N-1,math.floor((c+M)/w))+1)]
def metrics(h,valid,radius):
    xy=(np.arange(200)+.5-100)*10
    circle=(xy[:,None]**2+xy[None,:]**2)<=radius**2
    mask=valid&circle
    n=int(mask.sum());coverage=n/int(circle.sum())
    if coverage<.9:return dict(radius=radius,n=n,coverage=coverage,eligible=False)
    v=h[mask].astype(float);var=float(np.var(v));low=(h<10)&mask;lo=int(low.sum())
    a=mask[:,:-1]&mask[:,1:];b=mask[:-1,:]&mask[1:,:]
    edges=int(a.sum()+b.sum());d1=(h[:,:-1]-h[:,1:])[a].astype(float);d2=(h[:-1,:]-h[1:,:])[b].astype(float)
    rough=(float(d1@d1+d2@d2)/edges/(2*var)) if var>1e-8 and edges>0 else None
    diff=int(((low[:,:-1]!=low[:,1:])&a).sum()+((low[:-1,:]!=low[1:,:])&b).sum())
    expected=edges*2*lo*(n-lo)/(n*(n-1)) if n>1 else 0
    cluster=1-diff/expected if min(lo,n-lo)>=20 and min(lo,n-lo)/n>=.01 and expected>0 else None
    return dict(radius=radius,n=n,coverage=coverage,eligible=rough is not None,mean=float(v.mean()),sd=float(np.sqrt(var)),low_fraction=lo/n,edges=edges,unlike_edges=diff,expected_unlike=expected,roughness=rough,low_cluster=cluster)

def one(r):
    forest=str(r.forest);lat=float(r.lat);lon=float(r.lon);receipt=dict(forest=forest,lat=lat,lon=lon,tiles=[])
    # Same projection as source. Approximate local ground distance via cos(latitude).
    x=M*lon/180;y=M*math.asinh(math.tan(math.radians(lat)))/math.pi
    scale=1/math.cos(math.radians(lat));rad=1000*scale
    bounds=(x-rad,y-rad,x+rad,y+rad);receipt['bounds_3857']=bounds
    sources=[]
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR',GDAL_HTTP_TIMEOUT='25',GDAL_HTTP_MAX_RETRY='0',VSI_CACHE='TRUE'):
            for key,expected in keys(bounds):
                url=BASE+key+'.tif';head=requests.head(url,timeout=15,allow_redirects=True)
                rec=dict(key=key,url=url,status=head.status_code,etag=head.headers.get('ETag'),bytes=head.headers.get('Content-Length'),modified=head.headers.get('Last-Modified'),accept_ranges=head.headers.get('Accept-Ranges'));receipt['tiles'].append(rec)
                if head.status_code!=200:raise RuntimeError('public object status '+str(head.status_code))
                ds=rasterio.open('/vsicurl/'+url);sources.append(ds)
                rec.update(crs=str(ds.crs),shape=[ds.height,ds.width],resolution=list(ds.res),bounds=list(ds.bounds),dtype=ds.dtypes[0],nodata=ds.nodata,units=list(ds.units),scales=list(ds.scales),offsets=list(ds.offsets),mask_flags=[[str(z) for z in a] for a in ds.mask_flag_enums],tags=ds.tags())
                if ds.crs!=CRS3857 or ds.count!=1 or not (.5<ds.res[0]<2 and .5<ds.res[1]<2) or ds.scales[0]!=1 or ds.offsets[0]!=0:raise RuntimeError('unexpected source schema')
                if max(abs(a-b) for a,b in zip(ds.bounds,expected))>max(ds.res)*3:raise RuntimeError('tile bound mismatch')
            if not sources:raise RuntimeError('no intersecting tiles')
            # Read only bounded windows. Use floating sentinel to preserve the documented native validity mask.
            native,tr=merge(sources,bounds=bounds,res=sources[0].res,nodata=-9999,dtype='float32',target_aligned_pixels=True)
            native=native[0];good=np.isfinite(native)&(native>=0)&(native<=100);receipt['native_shape']=list(native.shape);receipt['native_valid_fraction']=float(good.mean())
            dst_num=np.zeros((200,200),np.float32);dst_cov=np.zeros_like(dst_num);dest=from_bounds(*bounds,200,200)
            for arr,out in [(np.where(good,native,0).astype('float32'),dst_num),(good.astype('float32'),dst_cov)]:
                reproject(arr,out,src_transform=tr,src_crs=CRS3857,dst_transform=dest,dst_crs=CRS3857,resampling=Resampling.average)
            valid=dst_cov>=.9
            h=np.divide(dst_num,dst_cov,out=np.full_like(dst_num,np.nan),where=dst_cov>0)
            h[~valid]=np.nan
            receipt['array_sha256']=hashlib.sha256(np.ascontiguousarray(h,dtype='<f4').tobytes()).hexdigest()
            receipt['valid_sha256']=hashlib.sha256(np.ascontiguousarray(valid,dtype='uint8').tobytes()).hexdigest()
            receipt['metrics']={str(rad):metrics(h,valid,rad) for rad in [1000,500]}
            receipt['status']='OK';return receipt,h,valid
    except Exception as exc:
        receipt['status']='FAIL';receipt['reason']=str(exc)[:500];return receipt,None,None
    finally:
        for s in sources:s.close()
def main():
    raw=COORD.read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+bytes(1)+raw).hexdigest()=='b896c98dd12d178db2e20c13fd8c50f629b41c43'
    d=pd.read_csv(COORD);assert len(d)==13 and not d.forest.duplicated().any()
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        results=list(pool.map(one,d.itertuples()))
    rows=[];arrays={}
    for r,h,valid in results:
        if h is not None:arrays[r['forest']+'_height']=h;arrays[r['forest']+'_valid']=valid
        print('SITE',json.dumps({k:v for k,v in r.items() if k not in ['tiles']}),flush=True)
        for radius,m in r.get('metrics',{}).items():
            rows.append(dict(forest=r['forest'],**m))
    good=[x for x in rows if x['radius']==1000 and x['eligible']]
    names={x['forest'] for x in good}
    support=dict(eligible=len(names),block=len(names&EXT),donor=len(names-EXT),gate=len(names)>=10 and len(names&EXT)>=4 and len(names-EXT)>=6)
    result={'source':BASE,'sites':[r for r,_,_ in results],'metrics':rows,'support':support}
    (HERE/'GEOMETRY_RECEIPT.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    pd.DataFrame(rows).to_csv(HERE/'GEOMETRY_METRICS.csv',index=False)
    np.savez_compressed(HERE/'GEOMETRY_WINDOWS.npz',**arrays)
    print('GEOMETRY_SUPPORT',json.dumps(support),flush=True)
    print('GEOMETRY_METRICS',json.dumps(rows,allow_nan=False),flush=True)
if __name__=='__main__':main()

"""Actual tropical ALS point-return geometry. No bat observations are assigned."""
from pathlib import Path
import json, hashlib, re
from urllib.parse import urljoin,urlparse,unquote
from html.parser import HTMLParser
import numpy as np
import requests,laspy
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from pyproj import CRS
from threadpoolctl import threadpool_limits
HERE=Path(__file__).resolve().parent
OUT=HERE/"results";OUT.mkdir(exist_ok=True)
CACHE=HERE/"cache";CACHE.mkdir(exist_ok=True)
PREFIX="/neodc/forestscan/data/french_guiana/paracou/ALS-Paracou-2022-PerPlot"
URL="https://data.ceda.ac.uk"+PREFIX
BUDGET=250*1024**2
PLOTS=["FG5c1","FG6c2","FG8c4","IRD-CNES"]
R={"status":"START","doi":"10.5285/7bef89a9dc404683a46642625a024a4b","files":[],"plots":[],"no_biological_fit":True}
class SourceStop(Exception):pass
def save():
    (OUT/"report.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
    print("TROPICAL_STATUS",R["status"],flush=True)
def require(x,m):
    if not x:raise SourceStop(m)
class Links(HTMLParser):
    def __init__(self):super().__init__();self.links=[]
    def handle_starttag(self,tag,attrs):
        if tag=="a":
            v=dict(attrs).get("href")
            if v:self.links.append(v)
def inventory():
    q=requests.get(URL,timeout=(15,30))
    R["listing"]={"http":q.status_code,"url":q.url,"bytes":len(q.content),"sha256":hashlib.sha256(q.content).hexdigest()}
    require(q.status_code==200,"public directory not available")
    p=Links();p.feed(q.text)
    urls={}
    for v in p.links:
        u=urlparse(urljoin(q.url.rstrip("/")+"/",v))
        path=unquote(u.path);name=path.split("/")[-1]
        if u.hostname not in {"data.ceda.ac.uk","dap.ceda.ac.uk"} or not path.startswith(PREFIX+"/") or not name.lower().endswith(".laz"):continue
        # Preserve the exact link advertised by the index. Previous replay
        # constructed the DAP URL; it returned HTTP 500. Only this official
        # linked route is considered (no alternate hosts or auth bypass).
        urls[name]=u.geturl()
    R["listing"]["laz_names"]=sorted(urls)
    print("TROPICAL_LISTING",json.dumps(R["listing"]),flush=True)
    require(len(urls)==4,"directory does not expose exactly four published LAZ files")
    # Exact filenames verified in public inventory run 47810360131.
    names={"FG5c1":"ALS_Paracou_2022_P5c1.laz","FG6c2":"ALS_Paracou_2022_P6c2.laz","FG8c4":"ALS_Paracou_2022_P8c4.laz","IRD-CNES":"ALS_Paracou_2022_CNESplot.laz"}
    require(set(urls)==set(names.values()),"published plot filenames differ from verified inventory")
    mapping={plot:(name,urls[name]) for plot,name in names.items()}
    for plot,(name,url) in mapping.items():print("TROPICAL_NAME_MATCH",plot,name,url,flush=True)
    return mapping
def download(name,url):
    q=R["files"];entry={"name":name,"url":url};q.append(entry)
    p=CACHE/name
    h=hashlib.sha256();n=0
    with requests.get(url,stream=True,timeout=(15,90)) as f:
        entry["http"]=f.status_code
        require(f.status_code==200,"public file request stopped: "+str(f.status_code))
        require(urlparse(f.url).hostname in {"dap.ceda.ac.uk","data.ceda.ac.uk"},"unexpected source redirect")
        with p.open("wb") as w:
            for chunk in f.iter_content(1024**2):
                if not chunk:continue
                n+=len(chunk);require(n+sum(x.get("bytes",0) for x in q[:-1])<=BUDGET,"source budget")
                h.update(chunk);w.write(chunk)
        if f.headers.get("Content-Length"):require(n==int(f.headers["Content-Length"]),"partial file")
    entry.update(bytes=n,sha256=h.hexdigest())
    with p.open("rb") as fh:require(fh.read(4)==b"LASF","not LAS")
    print("TROPICAL_FILE",json.dumps(entry),flush=True)
    return p
def reach(q,reverse=False):
    if reverse:q=q[:,:,::-1]
    a=q[:,:,0].copy();counts=[int(a.sum())]
    for j in range(1,q.shape[2]):
        # one horizontal face-neighbour step (or zero) per ascent step;
        # finite horizontal domain, no wrapped reachability.
        nxt=a.copy();nxt[1:,:]|=a[:-1,:];nxt[:-1,:]|=a[1:,:];nxt[:,1:]|=a[:,:-1];nxt[:,:-1]|=a[:,1:]
        a=nxt&q[:,:,j];counts.append(int(a.sum()))
    return np.asarray(counts)/q[:,:,0].size
def metrics(q):
    up=reach(q);down=reach(q,True)
    top=q[:,:,-1].mean();bottom=q[:,:,0].mean()
    return np.array([q.all(axis=2).mean(),up[-1],up[-1]/top if top>0 else 0.,down[-1],down[-1]/bottom if bottom>0 else 0.,(q[:,:,1:]&q[:,:,:-1]).mean()])
def shift(q,rng):
    p=np.empty_like(q)
    for k in range(q.shape[2]):
        p[:,:,k]=np.roll(q[:,:,k],tuple(rng.integers(q.shape[:2])),axis=(0,1))
    assert np.array_equal(p.sum((0,1)),q.sum((0,1)))
    for axis in (0,1):assert np.array_equal((p&np.roll(p,1,axis=axis)).sum((0,1)),(q&np.roll(q,1,axis=axis)).sum((0,1)))
    return p
def selftest():
    q=np.zeros((6,6,4),bool);q[2,2,:]=True
    assert np.isclose(metrics(q)[0],1/36) and metrics(q)[2]==1
    q[:,:,2]=False;assert metrics(q)[1]==0 and metrics(q)[3]==0
    q=np.zeros((6,6,4),bool)
    for j in range(4):q[1+j,2,j]=True
    assert metrics(q)[0]==0 and metrics(q)[2]==1 and metrics(q)[4]==1
    q=np.zeros((6,6,2),bool);q[0,2,0]=True;q[-1,2,1]=True
    assert metrics(q)[1]==0
    shift(q,np.random.default_rng(1))
def mask_returns(xyz,res,radius):
    # cube padded 4 m horizontally and 0–34 m vertically, center at zero.
    shape=(round(72/res),round(72/res),round(34/res))
    a=xyz[(abs(xyz[:,0])<36)&(abs(xyz[:,1])<36)&(xyz[:,2]>=0)&(xyz[:,2]<34)]
    j=np.floor((a+np.array([36.,36.,0.]))/res).astype(int)
    occ=np.zeros(shape,bool)
    if len(j):occ[tuple(j.T)]=True
    dist=ndi.distance_transform_edt(~occ)*res if occ.any() else np.full(shape,np.inf)
    d=round(4/res);k0=round(2/res);k1=round(30/res)
    return (dist>radius)[d:-d,d:-d,k0:k1],occ[d:-d,d:-d,k0:k1].mean((0,1))
def evaluate(xyz,res,radius,seed):
    q,return_fraction=mask_returns(xyz,res,radius)
    obs=metrics(q);rng=np.random.default_rng(seed)
    sim=np.stack([metrics(shift(q,rng)) for _ in range(199)])
    return {"voxel_m":res,"radius_m":radius,"candidate_fraction":float(q.mean()),"return_fraction_by_layer":return_fraction.tolist(),
            "candidate_fraction_by_layer":q.mean((0,1)).tolist(),"up_reachable_by_layer":reach(q).tolist(),
            "down_reachable_by_layer_reverse":reach(q,True).tolist(),
            "observed":obs.tolist(),"null_mean":sim.mean(0).tolist(),"null_q025":np.quantile(sim,.025,axis=0).tolist(),
            "null_q975":np.quantile(sim,.975,axis=0).tolist(),"difference":(obs-sim.mean(0)).tolist()}
def process(p,plot,index):
    row={"plot":plot,"status":"START"};R["plots"].append(row)
    try:
        las=laspy.read(p);header=las.header
        crs=header.parse_crs()
        # Dataset source catalogue specifies standard ForestScan projection.
        # Explicit parsed CRS preferred; no absent metadata assumed here.
        require(crs is not None and crs.is_projected and all(abs(x.unit_conversion_factor-1)<1e-8 for x in crs.axis_info[:2]),"projected metre CRS absent")
        row.update(points=len(las.points),crs=str(crs.to_epsg() or crs.name),scales=header.scales.tolist(),bbox_span=(header.maxs-header.mins).tolist())
        cls=np.asarray(las.classification,dtype=int)
        row["classification"]={str(int(k)):int(v) for k,v in zip(*np.unique(cls,return_counts=True))}
        cx,cy=np.floor((header.maxs[:2]+header.mins[:2])/2)
        x=np.asarray(las.x)-cx;y=np.asarray(las.y)-cy
        kept=(abs(x)<40)&(abs(y)<40)&~np.asarray(las.withheld,dtype=bool)&~np.isin(cls,[7,18])
        xyz=np.column_stack([x[kept],y[kept],np.asarray(las.z)[kept]]);cls=cls[kept]
        ground=xyz[cls==2];other=xyz[cls!=2]
        require(len(ground)>=4 and len(other)>0,"no ground or nonground support")
        tree=cKDTree(ground[:,:2])
        X,Y=np.meshgrid(np.arange(-31.5,32,1),np.arange(-31.5,32,1))
        gd,_=tree.query(np.column_stack([X.ravel(),Y.ravel()]))
        dist,j=tree.query(other[:,:2]);inpad=(abs(other[:,0])<36)&(abs(other[:,1])<36)
        require(inpad.any(),"no padded returns")
        row.update(max_grid_ground_distance=float(gd.max()),max_padded_return_ground_distance=float(dist[inpad].max()))
        require(gd.max()<=3 and dist[inpad].max()<=3,"ground distance gate")
        other=other[inpad].copy();other[:,2]-=ground[j[inpad],2]
        central=other[(abs(other[:,0])<32)&(abs(other[:,1])<32)]
        cover=len(np.unique(np.floor(central[central[:,2]>=5,:2]+32).astype(int),axis=0))/4096
        row.update(nonground_returns_per_m2=len(central)/4096,above5m_column_fraction=cover)
        require(len(central)/4096>=2 and cover>=.25,"return density or cover gate")
        row["results"]={}
        for label,res,radius,a in [("primary_r1",1,1,other),("primary_r2",1,2,other),("fine_r2",.5,2,other),("half_r2",1,2,other[np.random.default_rng(20261207+index).choice(len(other),len(other)//2,replace=False)])]:
            row["results"][label]=evaluate(a,res,radius,np.random.SeedSequence([20261207,index,int(2/res),radius]))
        row["status"]="COMPLETE_GEOMETRY_ONLY"
    except SourceStop as e:row.update(status="SUPPORT_STOP",reason=str(e))
    print("TROPICAL_PLOT",json.dumps({k:v for k,v in row.items() if k!="results"}),flush=True)
    if row.get("results"):
        print("TROPICAL_METRICS",plot,json.dumps({k:{m:v[m] for m in ["candidate_fraction","observed","null_mean","null_q975","difference"]} for k,v in row["results"].items()}),flush=True)
    save()
def main():
    selftest();save();mapping=inventory()
    R["metric_order"]=["straight_column_fraction","up_reachable_top_fraction","up_reachable_given_top_candidate","down_reachable_bottom_fraction","down_reachable_given_bottom_candidate","vertical_neighbor_overlap"]
    # Do not repeat the failed exact DAP route when the published link is identical.
    if all(url=="https://dap.ceda.ac.uk"+urlparse(url).path for _,url in mapping.values()):
        raise SourceStop("advertised links equal previously failed DAP route; no repeat")
    files={k:download(*v) for k,v in sorted(mapping.items())}
    for i,k in enumerate(PLOTS):process(files[k],k,i)
    good=[x for x in R["plots"] if x["status"]=="COMPLETE_GEOMETRY_ONLY"]
    R.update(status="COMPLETE_GEOMETRY_ONLY" if len(good)>=3 else "SUPPORT_STOP",passing_plots=len(good),new_biological_records=0)
    save()
    print("TROPICAL_DECISION",json.dumps({"status":R["status"],"passing_plots":len(good)}),flush=True)
if __name__=="__main__":
    try:
        with threadpool_limits(limits=1):main()
    except Exception as e:
        R.update(status="SOURCE_STOP" if isinstance(e,SourceStop) else "STOP_ERROR",error=type(e).__name__+": "+str(e)[:300]);save()
        print("TROPICAL_STOP",R["error"],flush=True)
        if not isinstance(e,SourceStop):raise

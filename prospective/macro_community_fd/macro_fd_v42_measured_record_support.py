"""V42: exact measured lidar support on fixed European occurrence cells. No outcome fits."""
import hashlib,io,itertools,json,os,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests,rasterio
from rasterio.windows import Window
from pyproj import Transformer
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from macro_fd_v5_structure import download
from macro_fd_v31_within_landscape_structure import yes,coverage
OUT=Path("v42_measured_record_support.json")
K=["cell_x","cell_y"]
GRAINS=(1,6,12)
CID="C2889522012-ORNL_CLOUD"
ARTS=[
    (15012939978,"afca6bf11fe5a75d7638a49de73b2cba1874e75d8cb24ed3f65c28957f25650a","all_bat_species_cell_source_year_environment.csv.gz","85ad737229aa7b10720a8d5c8bd0ea389f63f908c37871c7ce46ae87c9bed1d6"),
    (15012136742,"053567fa0cc43993aec472a3c5bc966a2c6df5306767e66ff6d65f826a7cf900","source_cell_year_observation_flags.csv.gz","de971292065a8aee3491880adb00a5623efae61bc83b2bd2ae4d663b45edf0f0")]
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V42_STAGE="+o["status"],flush=True)
def acquire_artifact(a):
    aid,zh,name,mh=a;buf=bytearray()
    url=f"https://api.github.com/repos/zuizui0223/batter/actions/artifacts/{aid}/zip"
    with requests.get(url,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"},stream=True,timeout=(20,90)) as r:
        r.raise_for_status()
        for b in r.iter_content(65536):
            buf.extend(b);assert len(buf)<40*1024**2
    assert hashlib.sha256(buf).hexdigest()==zh
    with zipfile.ZipFile(io.BytesIO(buf)) as z:
        assert z.testzip() is None and sum(i.file_size for i in z.infolist())<200*1024**2
        f=[i for i in z.infolist() if Path(i.filename).name==name];assert len(f)==1
        raw=z.read(f[0]);assert hashlib.sha256(raw).hexdigest()==mh
    return pd.read_csv(io.BytesIO(raw),compression="gzip",dtype={"species_key":str,"snapshot_species_key":str,"dataset_key":str,"year":str,"license":str},keep_default_na=False,low_memory=False)
def observations(o):
    d,f=[acquire_artifact(x) for x in ARTS]
    assert int(d.records.sum())==219960 and len(d[["snapshot_species_key",*K]].drop_duplicates())==23489
    keys=["species","snapshot_species_key",*K,"dataset_key","year","license"]
    assert not d.duplicated(keys).any() and not f.duplicated(keys).any()
    d=d.merge(f,on=keys,how="outer",suffixes=("","_audit"),validate="one_to_one",indicator=True)
    assert d._merge.eq("both").all() and d.records.eq(d.records_audit).all()
    assert int(d.flag_explicit_captive.sum())==0 and int(d.flag_roost_context.sum())==684 and (d.flag_roost_context<=d.records).all()
    d["clean_records"]=d.records-d.flag_roost_context
    d["label"]=d.species.astype(str).str.strip().str.replace(r"\s+"," ",regex=True).str.casefold()
    n=d.groupby("label").snapshot_species_key.nunique();k=d.groupby("snapshot_species_key").label.nunique()
    m=d.label.str.fullmatch(r"[a-z-]+ [a-z-]+")&d.snapshot_species_key.ne("")&d.label.isin(n[n==1].index)&d.snapshot_species_key.isin(k[k==1].index)
    m&=d.dataset_key.ne("")&d.year.str.fullmatch(r"20[0-9]{2}")&d.license.isin(["CC_BY_4_0","CC0_1_0","CC_BY_NC_4_0"])&d.clean_records.gt(0)
    d=d[m].copy()
    assert (d.bx==d.cell_x//200).all() and (d.by==d.cell_y//200).all()
    for a in K:assert np.all(d[a]==d[a].astype(int))
    d["legacy_forest"]=yes(d.forest_profile_support)
    o["observation_source"]={"artifacts":[{"id":a[0],"zip_sha256":a[1],"member":a[2],"member_sha256":a[3]} for a in ARTS],"original_records":219960,"original_species_cells":23489,"explicit_roost_records":684,"screened_records":int(d.clean_records.sum()),"screened_species":int(d.label.nunique()),"screened_cells":len(d[K].drop_duplicates())}
    return d
def pair_receipt(d):
    keep,rec=coverage(d)
    q=d[d.label.isin(keep)].drop_duplicates(["label",*K,"dataset_key","year","bx","by"])
    total=0;groups=0;strata=0
    for _,a in q.groupby(["dataset_key","year","bx","by"],sort=True):
        by={s:set(map(tuple,b[K].to_numpy(int))) for s,b in a.groupby("label")}
        if len(by)<2:continue
        found=False
        for s,t in itertools.combinations(sorted(by),2):
            n=len(by[s])*len(by[t])-len(by[s]&by[t])
            if n>0:total+=min(n,128);groups+=1;found=True
        strata+=int(found)
    return {"geographic_eligible_species":len(keep),"species_support":rec,"eligible_multi_species_strata":strata,"eligible_pair_groups":groups,"eligible_capped_pair_count":total}
def census(d):
    v={"records":int(d.clean_records.sum()),"species_cells":len(d[["label",*K]].drop_duplicates()),"cells_1km":len(d[K].drop_duplicates()),"species":int(d.label.nunique()),"providers":int(d.dataset_key.nunique()),"blocks":len(d[["bx","by"]].drop_duplicates())}
    v.update(pair_receipt(d));return v
def sensor_files(o,source):
    receipt=json.loads((ROOT/"V36_RELATIVE_HEIGHT_RESULT.json").read_text())["sources"][source]
    r=requests.get("https://cmr.earthdata.nasa.gov/search/granules.json",params={"collection_concept_id":CID,"page_size":2000},timeout=(20,90));r.raise_for_status()
    entries=r.json()["feed"]["entry"]
    import earthaccess
    auth=earthaccess.login(strategy="environment",persist=False);assert auth.authenticated
    session=earthaccess.get_requests_https_session();paths=[]
    for metric in ("rh98","rh50"):
        pin=receipt[metric];e=[e for e in entries if e["id"]==pin["granule"]];assert len(e)==1
        urls=sorted({x["href"] for x in e[0].get("links",[]) if x.get("href","").startswith("https://") and x["href"].split("?")[0].endswith("/"+pin["filename"]) and not x.get("inherited") and "/data#" in x.get("rel","")})
        assert len(urls)==1
        p=Path(pin["filename"]);a=download(session,urls[0],p,2*1024**3)
        assert a["sha256"]==pin["sha256"] and a["bytes"]==pin["bytes"]
        a.update(granule=pin["granule"],filename=pin["filename"]);o["sources"][source][metric]=a;paths.append(p)
    return paths
def domain_ok(keys,g,source):
    inv=Transformer.from_crs(6933,4326,always_xy=True)
    y0=keys[:,1]*g*1000;y1=(keys[:,1]+1)*g*1000
    lo=inv.transform(np.zeros(len(keys)),y0)[1];hi=inv.transform(np.zeros(len(keys)),y1)[1]
    if source=="gedi":return (lo>=-51.6)&(hi<=51.6)
    return lo>=51.6
def aggregate_cells(a,b,keys,g,source):
    assert a.shape==b.shape==(20038,40076) and a.crs==b.crs and a.crs.to_epsg()==4326 and a.transform==b.transform
    for x in (a,b):
        assert x.count==1 and x.nodata==-9999 and x.dtypes[0]=="float32" and x.scales[0]==1 and x.offsets[0]==0
        assert abs(x.transform.a-.00898296)<1e-8 and abs(x.transform.e+.00898293)<1e-8
    tr=a.transform;proj=Transformer.from_crs(4326,6933,always_xy=True)
    # EPSG:6933 x is linear in longitude; avoid antimeridian wrap on last edge.
    sx=(tr.c+np.arange(a.width+1)*tr.a)*proj.transform(1.,0.)[0]
    sy=proj.transform(np.zeros(a.height+1),np.clip(tr.f+np.arange(a.height+1)*tr.e,-90,90))[1]
    assert np.all(np.diff(sx)>0) and np.all(np.diff(sy)<0)
    domain=domain_ok(keys,g,source)
    contained=np.all((keys*g)//200==((keys+1)*g-1)//200,axis=1)
    support=domain&contained
    v=np.full((len(keys),3),np.nan);v[:,2]=0
    visits={"common_finite":0,"invalid_physical":0,"accepted":0}
    for i in sorted(np.flatnonzero(support),key=lambda j:(-keys[j,1],keys[j,0])):
        cx,cy=keys[i];x0,x1=cx*g*1000,(cx+1)*g*1000;y0,y1=cy*g*1000,(cy+1)*g*1000
        if x0<sx[0] or x1>sx[-1] or y0<sy[-1] or y1>sy[0]:continue
        c0=max(0,int(np.searchsorted(sx,x0,side="right")-1));c1=min(a.width,int(np.searchsorted(sx,x1,side="left")))
        r0=max(0,int(np.searchsorted(-sy,-y1,side="right")-1));r1=min(a.height,int(np.searchsorted(-sy,-y0,side="left")))
        assert c0<c1 and r0<r1
        w=Window(c0,r0,c1-c0,r1-r0)
        h=a.read(1,window=w,masked=True).astype(float).filled(np.nan)
        m=b.read(1,window=w,masked=True).astype(float).filled(np.nan)
        wx=np.maximum(0,np.minimum(x1,sx[c0+1:c1+1])-np.maximum(x0,sx[c0:c1]))
        wy=np.maximum(0,np.minimum(y1,sy[r0:r1])-np.maximum(y0,sy[r0+1:r1+1]))
        area=wy[:,None]*wx[None,:]
        assert np.isclose(area.sum(),(g*1000)**2,rtol=1e-8)
        finite=np.isfinite(h)&np.isfinite(m);good=finite&(h>=0)&(h<=150)&(m>=0)&(m<=h)
        visits["common_finite"]+=int(finite.sum());visits["invalid_physical"]+=int((finite&~good).sum());visits["accepted"]+=int(good.sum())
        ar=area[good].sum()
        v[i,2]=ar/(g*1000)**2
        if ar>0:v[i,:2]=[area[good]@h[good]/ar,area[good]@m[good]/ar]
    assert np.isfinite(v[:,2]).all() and v[:,2].min()>=0 and v[:,2].max()<=1+1e-8
    assert np.all(v[np.isfinite(v[:,0]),1]<=v[np.isfinite(v[:,0]),0]+1e-8)
    return v,domain,contained,visits
def main():
    o={"status":"START","scope":"observed record support only; no ecological or altitude fit","sources":{},"support":{}}
    save(o)
    try:
        d=observations(o);ct=d[K].drop_duplicates().sort_values(K).reset_index(drop=True)
        d=d.merge(ct.assign(cell_index=np.arange(len(ct))),on=K,validate="many_to_one")
        xy=ct[K].to_numpy(int);idx=d.cell_index.to_numpy(int)
        for source in ("gedi","icesat"):
            o["status"]="DOWNLOAD_"+source;o["sources"][source]={};save(o)
            paths=sensor_files(o,source);res={};o["support"][source]=res
            domain=domain_ok(xy,1,source)
            res["domain_1km"]={label:census(d[domain[idx]&flag]) for label,flag in (("all",np.ones(len(d),bool)),("legacy_forest",d.legacy_forest.to_numpy(bool)))}
            res["grains"]={};all_ok={t:domain.copy() for t in (.5,.25)}
            with rasterio.Env(GDAL_CACHEMAX=256*1024**2):
                with rasterio.open(paths[0]) as a,rasterio.open(paths[1]) as b:
                    for g in GRAINS:
                        o["status"]="AGGREGATE_"+source+"_"+str(g);save(o)
                        keys,inv=np.unique(xy//g,axis=0,return_inverse=True)
                        v,dom,contain,visits=aggregate_cells(a,b,keys,g,source)
                        h,m,f=v.T;profile=(h>=5)&np.isfinite(m)&dom&contain
                        rr={"candidate_context_cells":len(keys),"domain_context_cells":int(dom.sum()),"block_contained_domain_context_cells":int((dom&contain).sum()),"window_pixel_visits":visits,"thresholds":{}}
                        for t in (.5,.25):
                            ok=profile&(f>=t);ep=ok[inv]&domain;all_ok[t]&=ep
                            cc={}
                            for label,flag in (("all",np.ones(len(d),bool)),("legacy_forest",d.legacy_forest.to_numpy(bool))):
                                sub=d[ep[idx]&flag];r=census(sub)
                                r["context_cells"]=len(np.unique(inv[sub.cell_index.to_numpy(int)]))
                                cc[label]=r
                            rr["thresholds"][str(int(t*100))]=cc
                        res["grains"][str(g)]=rr;save(o)
            res["common_grain_endpoints"]={}
            for t in (.5,.25):
                res["common_grain_endpoints"][str(int(t*100))]={label:census(d[all_ok[t][idx]&flag]) for label,flag in (("all",np.ones(len(d),bool)),("legacy_forest",d.legacy_forest.to_numpy(bool)))}
            for p in paths:p.unlink()
            save(o)
        o["status"]="COMPLETE";save(o)
        # Full species tables retained in artifact; log compact aggregate counts.
        def slim(v):
            if isinstance(v,dict):return {k:slim(x) for k,x in v.items() if k!="species_support"}
            if isinstance(v,list):return [slim(x) for x in v]
            return v
        print("V42_RESULT="+json.dumps(slim(o),allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()

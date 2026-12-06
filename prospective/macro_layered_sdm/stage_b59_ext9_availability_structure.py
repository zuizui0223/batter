"""EXT9: availability-matched new parent sample; same EXT8 acquisition."""
import hashlib, json, math, sys, importlib.metadata, io, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
import stage_b59_ext7_shot_aggregation as e
SEED="EXT9_20261206"
REGIONS=[r for r in e.REGIONS if r!="Australasia"]
def members(path,pin,names):
    raw=path.read_bytes();e.req(e.sha(raw)==pin,path.name+" hash")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        e.req(z.testzip() is None,path.name+" CRC");out={}
        for name in names:
            h=[x for x in z.namelist() if x.endswith(name)];e.req(len(h)==1,name);out[name]=z.read(h[0])
        return out
def key(*x):return e.sha(("|".join(map(str,(SEED,*x)))).encode())
def plan(root,out):
    D=e.load(root,"scores.zip");R=e.load(root,"b54.zip");E=e.load(root,"gedi.zip");V=e.load(root,"environment.zip")
    old=e.select(root);excluded7={p["parent_id"] for p in old["selection"]};e.req(len(excluded7)==18,"EXT7 distinct parent IDs")
    old8=members(root/"ext8.zip","ac004a0da349bab7554aa719a6aca5919f50c21697894618cc531cf0ac3dfcce",["plan.json","source_summary.json","parents.csv"])
    e.req(e.sha(old8["plan.json"])=="0a4fac21a77f48fd32735557e8b1624756126c8effe47afa5bb4fd4a4b09d579","EXT8 plan pin")
    pp=json.loads(old8["plan.json"]);excluded8={v["parent_id"] for v in pp["parents"]}
    e.req(len(excluded8)==180 and not excluded7&excluded8,"EXT8 parent identity")
    rec=json.loads(old8["source_summary.json"]);e.req(rec["parent_csv_sha256"]==e.sha(old8["parents.csv"]) and rec["complete_parents"]==177,"EXT8 audit receipt")
    excluded=excluded7|excluded8
    raw=members(root/"b57.zip","8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213",["fine_trait_mapping.csv"])["fine_trait_mapping.csv"]
    names=R["names"];a=pd.read_csv(io.BytesIO(raw)).set_index("species").loc[names]
    e.req(np.array_equal(a.family,R["family"]) and np.array_equal(a.genus,R["genus"]),"exact measured-trait taxonomy")
    z=a[["AR","WL_N_m2"]].to_numpy(float);known=np.isfinite(z).all(1)&(z>0).all(1)
    e.req(known.sum()==264,"availability roster only");del z
    M=np.unpackbits(R["packed"],axis=1,count=51120);e.req(M.shape==(1141,51120) and M.sum()==335117,"range census")
    N=M.sum(0);n=M[known].sum(0);cov=n/np.maximum(N,1)
    eligible_trait=(n>=5)&(cov>=.25)
    baseline={r:int(((D.region==r)&eligible_trait[D.parent_id]).sum()) for r in e.REGIONS}
    e.req(baseline=={"Europe":253,"North_America":565,"East_Asia":517,"South_America":1074,"Africa":800,"Australasia":73},"baseline availability replay")
    te=E["transform"];tr=R["transform"];reg=np.asarray(E["regions"])[E["region"].astype(int)]
    x=te[2]+(E["col"]+.5)*te[0];y=te[5]+(E["row"]+.5)*te[4]
    row=np.floor((y-tr[5])/tr[4]).astype(int);col=np.floor((x-tr[2])/tr[0]).astype(int);pid=row*360+col
    rank=np.array([e.REGIONS.index(str(z)) for z in reg]);rc=np.zeros((51120,6),np.int32);np.add.at(rc,(pid,rank),1)
    keep=rank==rc.argmax(1)[pid];h=np.expm1(V["values"][:,0])
    inv=Transformer.from_crs(6933,4326,always_xy=True);_,l1=inv.transform(x,y-abs(te[4])/2);_,l2=inv.transform(x,y+abs(te[4])/2)
    eligible=keep&np.isin(pid,D.parent_id)&eligible_trait[pid]&~np.isin(pid,list(excluded))&(h>=10)&(h<=80)&(np.minimum(l1,l2)>=-51.6)&(np.maximum(l1,l2)<=51.6)
    result={"stage":"EXT9 frozen availability selection","source_pins":{**{k:v[0] for k,v in e.PINS.items()},"b57.zip":"8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213","ext8.zip":"ac004a0da349bab7554aa719a6aca5919f50c21697894618cc531cf0ac3dfcce"},"excluded_EXT7":sorted(excluded7),"excluded_EXT8":sorted(excluded8),"baseline_trait_eligible":baseline,"regions":{},"parents":[]}
    for region in REGIONS:
        idx=np.flatnonzero(eligible&(reg==region));groups={}
        for k in idx:groups.setdefault(int(pid[k]),[]).append(int(k))
        groups={p:v for p,v in groups.items() if len(v)>=2};blocks={}
        for p in groups:blocks.setdefault((p//360//10,p%360//10),[]).append(p)
        bs=sorted(blocks,key=lambda b:key(region,*b));blocks={b:sorted(blocks[b],key=lambda p:key(region,p)) for b in bs}
        selected=[]
        while len(selected)<30 and any(blocks[b] for b in bs):
            for b in bs:
                if blocks[b] and len(selected)<30:selected.append(blocks[b].pop(0))
        e.req(len(selected)==30,region+" new support")
        result["regions"][region]={"candidate_parents":len(groups),"candidate_windows":sum(map(len,groups.values())),"candidate_blocks":len(bs),"selected_parents":len(selected),"selected_blocks":len({(p//360//10,p%360//10) for p in selected})}
        for j,p in enumerate(selected):
            v=sorted(groups[p],key=lambda k:(h[k],E["row"][k],E["col"][k]));w=[]
            for half,ks in enumerate(np.array_split(v,2),1):
                k=min(ks,key=lambda k:key(region,p,E["row"][k],E["col"][k]))
                w.append({"half":half,"row":int(E["row"][k]),"col":int(E["col"][k]),"cached_RH98":float(h[k]),"bounds":[float(x[k]-te[0]/2),float(y[k]-abs(te[4])/2),float(x[k]+te[0]/2),float(y[k]+abs(te[4])/2)]})
            result["parents"].append({"region":region,"parent_id":p,"row":p//360,"col":p%360,"shard":j//10,"n_eligible_windows":len(v),"windows":w})
    e.req(len({p["parent_id"] for p in result["parents"]})==len(result["parents"]),"parent uniqueness")
    e.req(len({(w["row"],w["col"]) for p in result["parents"] for w in p["windows"]})==2*len(result["parents"]),"window uniqueness")
    out.mkdir(exist_ok=True,parents=True);e.dump(out/"plan.json",result);print("EXT9_PLAN",json.dumps(result["regions"]),e.sha((out/"plan.json").read_bytes()),flush=True)
def acquire(planfile,out,region,shard):
    import geopandas as gpd
    from shapely.geometry import box
    import gedidb as gdb
    raw=planfile.read_bytes();p=json.loads(raw);out.mkdir(exist_ok=True,parents=True)
    report={"region":region,"shard":shard,"plan_sha256":e.sha(raw),"status":"START","parents":[]}
    def save():e.dump(out/"receipt.json",report)
    save()
    d=json.loads(importlib.metadata.distribution("gedidb").read_text("direct_url.json"));e.req(d["vcs_info"]["commit_id"]==e.UPSTREAM,"source pin")
    provider=gdb.GEDIProvider(storage_type="s3",s3_bucket="dog-ext--gedidb--gedi-l2-l4-v003",url="https://s3.gfz.de",config_overrides={"vfs.s3.no_sign_request":"true","vfs.s3.connect_timeout_ms":"15000","vfs.s3.request_timeout_ms":"90000","vfs.s3.max_parallel_ops":"4","sm.compute_concurrency_level":"4","sm.io_concurrency_level":"4","py.init_buffer_bytes":"1048576"})
    try:
        meta=provider.get_available_variables();needed={v.split(":")[0] for v in e.FIELDS};e.req(needed.issubset(meta.index),"source schema")
        report["metadata"]={k:{str(c):str(x)[:800] for c,x in v.items() if x!=""} for k,v in meta.loc[sorted(needed)].fillna("").astype(str).iterrows()}
        e.req([int(float(x)) for x in report["metadata"]["pavd_z"]["profile_labels"].split(",")]==list(range(0,150,5)),"PAVD labels")
        e.req(98 in [int(float(x)) for x in report["metadata"]["rh"]["profile_labels"].split(",")],"height label")
        inv=Transformer.from_crs(6933,4326,always_xy=True);fwd=Transformer.from_crs(4326,6933,always_xy=True)
        total=0;ids_seen=set()
        for parent in [v for v in p["parents"] if v["region"]==region and v["shard"]==shard]:
            pr={**{k:v for k,v in parent.items() if k!="windows"},"windows":[]}
            report["parents"].append(pr)
            for window in parent["windows"]:
                rec={"selection":window,"status":"QUERY_START"};pr["windows"].append(rec);save()
                try:
                    if total>=2000000:raise ValueError("shard budget reached")
                    l,b,r,t=window["bounds"];ll,bb=inv.transform(l,b);rr,tt=inv.transform(r,t)
                    data=provider.get_data(variables=e.FIELDS,geometry=gpd.GeoDataFrame(geometry=[box(ll,bb,rr,tt)],crs="EPSG:4326"),start_time=e.START,end_time=e.END,query_type="bounding_box",return_type="dataframe")
                    n=0 if data is None else len(data);total+=n;rec["returned"]=n
                    e.req(n<=100000 and total<=2000000,"shot budget")
                    if not n:rec["status"]="NO_SHOTS";save();continue
                    e.req({"latitude","longitude","time","shot_number","pavd_z","rh_p98",*e.FIELDS[2:]}.issubset(data.columns),"returned schema")
                    xx,yy=fwd.transform(data.longitude.to_numpy(float),data.latitude.to_numpy(float));time=pd.to_datetime(data.time,errors="coerce",utc=True)
                    inside=np.asarray((xx>=l)&(xx<r)&(yy>=b)&(yy<t)&time.ge(pd.Timestamp(e.START,tz="UTC"))&time.lt(pd.Timestamp(e.END,tz="UTC")+pd.Timedelta(days=1)))
                    data=data.loc[inside].copy();xx=xx[inside];yy=yy[inside];time=time.loc[inside];rec["inside"]=len(data)
                    e.req(data.shot_number.notna().all() and not data.shot_number.duplicated().any(),"shot ID")
                    if not len(data):rec["status"]="NO_IN_CELL_SHOTS";save();continue
                    P=np.asarray(data.pavd_z.tolist(),float);e.req(P.shape==(len(data),30),"profile dimensions");P=P[:,:16]
                    def f(k):return pd.to_numeric(data[k],errors="coerce").to_numpy(float)
                    h=f("rh_p98");pai=f("pai");cover=f("cover");dz=f("dz")
                    q=(data.l2a_quality_flag_rel3.eq(1)&data.l2b_quality_flag_rel3.eq(1)&data.degrade_flag.eq(0)&data.sensitivity.between(.9,1)).to_numpy(bool)
                    phys=np.isfinite(P).all(1)&(P>=0).all(1)&(P.sum(1)>0)&np.isfinite(h)&(h>=10)&(h<=80)&np.isfinite(pai)&(pai>=0)&np.isfinite(cover)&(cover>=0)&(cover<=100)&np.isfinite(dz)&np.isclose(dz,5)
                    good=q&phys
                    P=P[good];h=h[good];pai=pai[good];cover=cover[good];xx=xx[good];yy=yy[good];day=time.loc[good].dt.strftime("%Y-%m-%d").to_numpy(dtype=str);sid=data.loc[good,"shot_number"].astype(str).to_numpy(dtype=str)
                    if len(h):
                        _,ok,_=e.relative(P,h);P=P[ok];h=h[ok];pai=pai[ok];cover=cover[ok];xx=xx[ok];yy=yy[ok];day=day[ok];sid=sid[ok]
                    rec["accepted"]=len(h);rec["dates"]=len(np.unique(day));rec["accepted_fraction"]=len(h)/n
                    e.req(not ids_seen.intersection(sid.tolist()),"cross-window shot duplicates");ids_seen.update(sid.tolist())
                    if len(h)<25 or rec["dates"]<2:rec["status"]="SUPPORT_STOP";save();continue
                    m=e.measurement(P,h);m["mean_PAI"]=float(pai.mean());m["mean_cover_native"]=float(cover.mean());m["cover_quantiles"]=np.quantile(cover,[0,.25,.5,.75,1]).tolist()
                    rec["primary"]=m
                    sub=np.c_[np.floor((xx-l)/1000).astype(int),np.floor((yy-b)/1000).astype(int)];_,iv=np.unique(sub,axis=0,return_inverse=True);count=np.bincount(iv)
                    rec["occupied_1km"]=len(count);rec["occupied_1km_ge5"]=int((count>=5).sum());kk=count[iv]>=5
                    rec["equal_subcell"]=e.measurement(P[kk],h[kk],1/count[iv[kk]]) if (count>=5).sum()>=4 and kk.sum()>=25 and len(np.unique(day[kk]))>=2 else None
                    rawpath=out/f"p{parent['parent_id']}_h{window['half']}.npz"
                    np.savez_compressed(rawpath,profile=P,height=h,pai=pai,cover=cover,x_offset=xx-l,y_offset=yy-b,day=day,shot_id=sid)
                    rec["raw_sha256"]=e.sha(rawpath.read_bytes());rec["status"]="MEASURED"
                    print("EXT9_WINDOW",region,parent["parent_id"],window["half"],len(h),flush=True)
                except Exception as ex:rec.update(status="SOURCE_OR_QC_STOP",error=type(ex).__name__+": "+str(ex)[:180])
                save()
            pr["status"]="COMPLETE" if len(pr["windows"])==2 and all(w["status"]=="MEASURED" for w in pr["windows"]) else "INCOMPLETE"
            save()
        report["status"]="COMPLETE";save();print("EXT9_SHARD",region,shard,"complete_parents",sum(x["status"]=="COMPLETE" for x in report["parents"]),"returned",total,flush=True)
    finally:provider.close()
if __name__=="__main__":
    if sys.argv[1]=="plan":plan(Path(sys.argv[2]),Path(sys.argv[3]))
    elif sys.argv[1]=="acquire":acquire(Path(sys.argv[2]),Path(sys.argv[3]),sys.argv[4],int(sys.argv[5]))
    else:raise ValueError("mode")

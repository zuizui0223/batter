"""B59 EXT7: paired GFZ GEDI V3 shot vs aggregation measurement audit."""
import argparse, hashlib, io, json, math, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer

REGIONS=["Europe","North_America","East_Asia","South_America","Africa","Australasia"]
PINS={
 "scores.zip":("61ce44401aa62d79d5ebce4a90392c76f01ada0a07b5fb9396f730f15dd5ae65","h1_parent_results.csv",None),
 "b54.zip":("1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f","all_bat_range_cache.npz","dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8"),
 "gedi.zip":("c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3","gedi_absolute_profiles.npz","1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77"),
 "environment.zip":("843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7","native_environment_cache.npz","6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf")}
FIELDS=["pavd_z","rh:98","pai","cover","dz","l2a_quality_flag_rel3","l2b_quality_flag_rel3","degrade_flag","sensitivity"]
START="2019-04-17"; END="2023-03-16"
UPSTREAM="cb42331f86fd64e4e9d4b9e5ecac7abadb6c2cd9"
def sha(v):return hashlib.sha256(v).hexdigest()
def req(ok,msg):
    if not bool(ok):raise ValueError(msg)
def dump(path,x):
    Path(path).write_text(json.dumps(x,indent=2,allow_nan=False,default=lambda z:z.item() if isinstance(z,np.generic) else str(z))+"\n")
def load(root,k):
    h,n,m=PINS[k];b=(root/k).read_bytes();req(sha(b)==h,k+" outer pin")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        req(z.testzip() is None,k+" CRC")
        hit=[x for x in z.namelist() if x.endswith(n)];req(len(hit)==1,k+" member")
        b=z.read(hit[0])
    if m:req(sha(b)==m,k+" member pin")
    if n.endswith(".npz"):
        with np.load(io.BytesIO(b),allow_pickle=False) as v:return {q:v[q].copy() for q in v.files}
    return pd.read_csv(io.BytesIO(b),usecols=["parent_id","region","native_count","RH98","within_entropy"])
def ent(q):
    v=np.zeros_like(q,dtype=float);np.log(q,out=v,where=q>0)
    return -(q*v).sum(axis=-1)
def relative(P,h,nb=5):
    P=np.atleast_2d(P);h=np.atleast_1d(h)
    e=np.arange(17)*5
    b=h[:,None]*np.linspace(0,1,nb+1)
    m=np.column_stack([(P*np.maximum(0,np.minimum(b[:,i+1,None],e[1:])-np.maximum(b[:,i,None],e[:-1]))).sum(1) for i in range(nb)])
    s=m.sum(1)
    good=s>1e-12
    q=np.divide(m,s[:,None],out=np.zeros_like(m),where=good[:,None])
    return q,good,1-s/np.maximum(P.sum(1)*5,1e-300)
def longest(q,threshold):
    low=q<threshold/q.shape[1]
    run=np.zeros(len(q),int);best=run.copy()
    for j in range(q.shape[1]):
        run=(run+1)*low[:,j];best=np.maximum(run,best)
    return best/q.shape[1]
def measurement(P,h,w=None,nb=5,threshold=.5):
    n=len(P)
    if w is None:w=np.ones(n)/n
    w=np.asarray(w,float);w=w/w.sum()
    p=P/P.sum(1)[:,None]
    q,ok,above=relative(P,h,nb);req(ok.all(),"relative shot mass")
    qbar=w@q;Pbar=w@P;hbar=w@h
    r,good,above_c=relative(Pbar,hbar,nb);req(good[0],"relative aggregate mass")
    ea=ent(q)/np.log(nb);ec=float(ent(r)[0]/np.log(nb))
    eb=float(ent(qbar)/np.log(nb))
    la=longest(q,threshold);lb=float(longest(qbar[None,:],threshold)[0]);lc=float(longest(r,threshold)[0])
    absolute_A=float(w@ent(p)/np.log(16));absolute_B=float(ent(w@p)/np.log(16))
    mass=P.sum(1);wm=w*mass;wm/=wm.sum()
    abs_C=float(ent(Pbar/Pbar.sum())/np.log(16));abs_A_mass=float(wm@ent(p)/np.log(16))
    def jsd(v,weights):
        mix=weights@v;log=np.zeros_like(v);np.log(v,out=log,where=v>0)
        lm=np.zeros_like(mix);np.log(mix,out=lm,where=mix>0)
        return float(weights@((v*(log-lm)).sum(1)))
    j_rel=eb-float(w@ea);j_abs=absolute_B-absolute_A;j_mass=abs_C-abs_A_mass
    req(min(j_rel,j_abs,j_mass)>=-1e-10,"Jensen inequality")
    req(abs(j_rel-jsd(q,w)/np.log(nb))<1e-10 and abs(j_abs-jsd(p,w)/np.log(16))<1e-10 and abs(j_mass-jsd(p,wm)/np.log(16))<1e-10,"JSD identity")
    return {"n":n,"RH98_mean":float(hbar),"relative_A":float(w@ea),"relative_B":eb,"relative_C":ec,"relative_C_minus_A":ec-float(w@ea),"relative_B_minus_A":j_rel,"relative_C_minus_B":ec-eb,"low_A":float(w@la),"low_B":lb,"low_C":lc,"low_A_minus_C":float(w@la)-lc,"shot_relative_ge98_fraction":float(w@(ea>=.98)),"shot_zero_low_fraction":float(w@(la==0)),"above_RH98_A":float(w@above),"above_RH98_C":float(above_c[0]),"absolute_A":absolute_A,"absolute_B":absolute_B,"absolute_C_mass":abs_C,"absolute_A_mass":abs_A_mass,"absolute_B_minus_A":j_abs,"absolute_C_minus_A_mass":j_mass}
def select(root):
    D=load(root,"scores.zip");R=load(root,"b54.zip");E=load(root,"gedi.zip");V=load(root,"environment.zip")
    req(len(D)==3774 and D.parent_id.is_unique,"B58 parent roster")
    req(all(np.array_equal(E[k],V[k]) for k in ("row","col","region","regions")),"native identity")
    req(np.array_equal(E["height_edges_m"],np.arange(17)*5),"height bins")
    te=E["transform"];tr=R["transform"];req(te[1]==te[3]==tr[1]==tr[3]==0 and te[0]>0 and te[4]<0,"geometry")
    x=te[2]+(E["col"]+.5)*te[0];y=te[5]+(E["row"]+.5)*te[4]
    rr=np.floor((y-tr[5])/tr[4]).astype(int);cc=np.floor((x-tr[2])/tr[0]).astype(int)
    pid=rr*360+cc;reg=np.asarray(E["regions"])[E["region"].astype(int)]
    rank=np.array([REGIONS.index(str(z)) for z in reg])
    rc=np.zeros((51120,len(REGIONS)),dtype=np.int32);np.add.at(rc,(pid,rank),1)
    keep=rank==rc.argmax(1)[pid]
    P=E["mean_PAVD"].astype(float);P=P/P.sum(1)[:,None]
    count=np.bincount(pid[keep],minlength=51120);eh=np.bincount(pid[keep],weights=ent(P[keep]),minlength=51120)/np.maximum(count,1)
    req(np.array_equal(count[D.parent_id],D.native_count),"native count replay")
    req(np.allclose(eh[D.parent_id],D.within_entropy,rtol=1e-8,atol=1e-8),"entropy replay")
    h=np.expm1(V["values"][:,0]);inv=Transformer.from_crs(6933,4326,always_xy=True)
    _,l1=inv.transform(x,y-abs(te[4])/2);_,l2=inv.transform(x,y+abs(te[4])/2)
    eligible=keep&np.isin(pid,D.parent_id)&(h>=10)&(h<=80)&(np.minimum(l1,l2)>=-51.6)&(np.maximum(l1,l2)<=51.6)
    ans={"transform":te.tolist(),"source_hashes":{k:v[0] for k,v in PINS.items()},"selection":[],"strata":[]}
    for region in REGIONS:
        idx=np.flatnonzero(eligible&(reg==region))
        ix=idx[np.lexsort((E["col"][idx],E["row"][idx],h[idx]))]
        used=set()
        for j,chunk in enumerate(np.array_split(ix,3),1):
            info={"region":region,"tercile":j,"candidate_cells":len(chunk)}
            if not len(chunk):ans["strata"].append({**info,"status":"EMPTY"});continue
            info.update(RH98_min=float(h[chunk].min()),RH98_max=float(h[chunk].max()))
            order=sorted(chunk,key=lambda k:sha(f"EXT7_20261206|{region}|{E['row'][k]}|{E['col'][k]}".encode()))
            choice=next((k for k in order if int(pid[k]) not in used),None)
            if choice is None:ans["strata"].append({**info,"status":"NO_DISTINCT_PARENT"});continue
            k=choice;used.add(int(pid[k]))
            item={"region":region,"tercile":j,"row":int(E["row"][k]),"col":int(E["col"][k]),"parent_id":int(pid[k]),"cached_RH98":float(h[k]),"cached_cover":float(V["values"][k,8]),"cached_profile":E["mean_PAVD"][k].astype(float).tolist(),"bounds":[float(x[k]-te[0]/2),float(y[k]-abs(te[4])/2),float(x[k]+te[0]/2),float(y[k]+abs(te[4])/2)]}
            ans["selection"].append(item);ans["strata"].append({**info,"status":"SELECTED"})
    return ans
def grouped(P,h,day,xx,yy,l,b,side,threshold_n=25):
    sub=np.c_[np.floor((xx-l)/side).astype(int),np.floor((yy-b)/side).astype(int)]
    _,iv=np.unique(sub,axis=0,return_inverse=True)
    count=np.bincount(iv);rows=[]
    for i,n in enumerate(count):
        ix=iv==i
        if n>=threshold_n and len(np.unique(day[ix]))>=2:rows.append(measurement(P[ix],h[ix]))
    return {"occupied_subcells":len(count),"eligible_subcells":len(rows),"eligible_shots":sum(v["n"] for v in rows),"mean_relative_C_minus_A":float(np.mean([v["relative_C_minus_A"] for v in rows])) if rows else None,"mean_low_A_minus_C":float(np.mean([v["low_A_minus_C"] for v in rows])) if rows else None,"mean_absolute_B_minus_A":float(np.mean([v["absolute_B_minus_A"] for v in rows])) if rows else None,"rows":rows}
def run_region(root,out,region):
    import importlib.metadata
    import geopandas as gpd
    from shapely.geometry import box
    import gedidb as gdb
    plan=select(root);dump(out/"selection.json",plan)
    choices=[x for x in plan["selection"] if x["region"]==region]
    report={"region":region,"selection_sha256":sha((out/"selection.json").read_bytes()),"cells":[],"status":"START","source":"GFZ public GEDIDB V3","date_range":[START,END]}
    def save():
        dump(out/"result.json",report)
        print("EXT7_REGION",region,report["status"],len(report["cells"]),flush=True)
    save()
    provider=None
    try:
        d=json.loads(importlib.metadata.distribution("gedidb").read_text("direct_url.json"))
        req(d["vcs_info"]["commit_id"]==UPSTREAM,"provider pin")
        provider=gdb.GEDIProvider(storage_type="s3",s3_bucket="dog-ext--gedidb--gedi-l2-l4-v003",url="https://s3.gfz.de",config_overrides={"vfs.s3.no_sign_request":"true","vfs.s3.connect_timeout_ms":"15000","vfs.s3.request_timeout_ms":"90000","vfs.s3.max_parallel_ops":"4","sm.compute_concurrency_level":"4","sm.io_concurrency_level":"4","py.init_buffer_bytes":"1048576"})
        meta=provider.get_available_variables();needed={v.split(":")[0] for v in FIELDS};req(needed.issubset(meta.index),"source fields")
        report["metadata"]={k:{str(c):str(x)[:800] for c,x in row.items() if x!=""} for k,row in meta.loc[sorted(needed)].fillna("").astype(str).iterrows()}
        req([int(float(x)) for x in report["metadata"]["pavd_z"]["profile_labels"].split(",")]==list(range(0,150,5)),"vertical source labels")
        req(98 in [int(float(x)) for x in report["metadata"]["rh"]["profile_labels"].split(",")],"RH98 label")
        report["status"]="SCHEMA_VERIFIED";save()
        inv=Transformer.from_crs(6933,4326,always_xy=True);fwd=Transformer.from_crs(4326,6933,always_xy=True)
        n_return=0
        for choice in choices:
            rec={"selection":choice,"status":"QUERY_START"};report["cells"].append(rec);save()
            try:
                l,b,r,t=choice["bounds"];ll,bb=inv.transform(l,b);rr,tt=inv.transform(r,t)
                data=provider.get_data(variables=FIELDS,geometry=gpd.GeoDataFrame(geometry=[box(ll,bb,rr,tt)],crs="EPSG:4326"),start_time=START,end_time=END,query_type="bounding_box",return_type="dataframe")
                n=0 if data is None else len(data);n_return+=n;rec["returned_shots"]=n
                req(n<=100000 and n_return<=300000,"shot budget")
                if not n:rec["status"]="NO_SHOTS";save();continue
                required={"latitude","longitude","time","shot_number","pavd_z","rh_p98",*FIELDS[2:]};req(required.issubset(data.columns),"returned fields")
                xx,yy=fwd.transform(data.longitude.to_numpy(float),data.latitude.to_numpy(float));time=pd.to_datetime(data.time,errors="coerce",utc=True)
                inside=np.asarray((xx>=l)&(xx<r)&(yy>=b)&(yy<t)&time.ge(pd.Timestamp(START,tz="UTC"))&time.lt(pd.Timestamp(END,tz="UTC")+pd.Timedelta(days=1)))
                data=data.loc[inside].copy();xx=xx[inside];yy=yy[inside];time=time.loc[inside]
                rec["in_cell_shots"]=len(data);req(data.shot_number.notna().all() and not data.shot_number.duplicated().any(),"shot identity")
                if not len(data):rec["status"]="NO_IN_CELL_SHOTS";save();continue
                P=np.asarray(data.pavd_z.tolist(),float);req(P.shape==(len(data),30),"profile shape")
                P=P[:,:16];h=pd.to_numeric(data.rh_p98,errors="coerce").to_numpy(float)
                pai=pd.to_numeric(data.pai,errors="coerce").to_numpy(float);cover=pd.to_numeric(data.cover,errors="coerce").to_numpy(float);dz=pd.to_numeric(data.dz,errors="coerce").to_numpy(float)
                q=(data.l2a_quality_flag_rel3.eq(1)&data.l2b_quality_flag_rel3.eq(1)&data.degrade_flag.eq(0)&data.sensitivity.between(.9,1)).to_numpy(bool)
                physical=np.isfinite(P).all(1)&(P>=0).all(1)&(P.sum(1)>0)&np.isfinite(h)&(h>=10)&(h<=80)&np.isfinite(pai)&(pai>=0)&np.isfinite(cover)&(cover>=0)&(cover<=100)&np.isfinite(dz)&np.isclose(dz,5)
                good=q&physical
                P=P[good];h=h[good];xx=xx[good];yy=yy[good];day=time.loc[good].dt.strftime("%Y-%m-%d").to_numpy(dtype=str);sid=data.loc[good,"shot_number"].astype(str).to_numpy(dtype=str)
                rec["quality_before_relative"]=len(h)
                if len(h):
                    _,ok,_=relative(P,h);P=P[ok];h=h[ok];xx=xx[ok];yy=yy[ok];day=day[ok];sid=sid[ok]
                rec["accepted_shots"]=len(h);rec["dates"]=len(np.unique(day))
                if len(h)<25 or rec["dates"]<2:rec["status"]="SUPPORT_STOP";save();continue
                rec["primary"]=measurement(P,h)
                rec["sensitivity"]={"min50":measurement(P,h) if len(h)>=50 else None,"four_bins":measurement(P,h,nb=4),"density25":measurement(P,h,threshold=.25),"density75":measurement(P,h,threshold=.75)}
                k=h>=20
                rec["sensitivity"]["height20"]=measurement(P[k],h[k]) if k.sum()>=25 and len(np.unique(day[k]))>=2 else None
                rec["subcell"]={str(side):grouped(P,h,day,xx,yy,l,b,side) for side in (1000,3000)}
                sub=np.c_[np.floor((xx-l)/1000).astype(int),np.floor((yy-b)/1000).astype(int)]
                _,iv=np.unique(sub,axis=0,return_inverse=True);count=np.bincount(iv);k=count[iv]>=5
                if (count>=5).sum()>=4 and k.sum()>=25 and len(np.unique(day[k]))>=2:
                    w=1/count[iv[k]];rec["equal_subcell_weight"]=measurement(P[k],h[k],w)
                else:rec["equal_subcell_weight"]=None
                cprof=np.asarray(choice["cached_profile"]);ch=choice["cached_RH98"]
                rec["cached_V2_descriptor"]=measurement(cprof[None,:],np.array([ch]))
                raw=out/f"shots_t{choice['tercile']}.npz"
                np.savez_compressed(raw,profile=P,height=h,x_offset=xx-l,y_offset=yy-b,day=day,shot_id=sid)
                rec["raw_sha256"]=sha(raw.read_bytes());rec["status"]="MEASURED"
                print("EXT7_CELL",region,choice["tercile"],len(h),rec["primary"]["relative_C_minus_A"],rec["primary"]["low_A_minus_C"],flush=True)
            except Exception as e:
                rec.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__,error=str(e)[:200])
            save()
            if n_return>300000:break
        report["status"]="COMPLETE";save()
    except Exception as e:
        report.update(status="SOURCE_STOP",error_type=type(e).__name__,error=str(e)[:200]);save()
    finally:
        if provider is not None:provider.close()
def selftest():
    P=np.array([[1.,0,1,0]+[0.]*12,[0.,1,0,1]+[0.]*12])
    h=np.array([20.,20.])
    x=measurement(P,h,nb=4)
    req(abs(x["relative_A"]-.5)<1e-12 and abs(x["relative_B"]-1)<1e-12 and abs(x["relative_C_minus_A"]-.5)<1e-12,"synthetic entropy")
    req(abs(x["low_A"]-.25)<1e-12 and x["low_C"]==0,"synthetic low band")
    print("EXT7_SELFTEST_OK")
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("root",type=Path);ap.add_argument("out",type=Path);ap.add_argument("region",choices=REGIONS);a=ap.parse_args()
    a.out.mkdir(parents=True,exist_ok=True);selftest();run_region(a.root,a.out,a.region)

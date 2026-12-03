#!/usr/bin/env python3
"""V12 native canopy-neighborhood proxies, matched vertical endpoint prediction."""
import argparse,json,math,hashlib
from pathlib import Path
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from pyproj import Transformer
from scipy.special import stdtr
import v10_heading as v10
import arcgis_wall_to_wall as arc
v9=v10.v9;v7=v10.v7;v8=v10.v8;v1=v10.v1;v2=v10.v2;wall=v10.wall;need=v10.need
H=v10.H;U=v10.U;J=v10.J
PANELS=v10.PANELS;MODELS=["C","D","B","M","F"]
CONTRASTS=[("C","D"),("D","B"),("B","M"),("M","F"),("B","F"),("C","F")]
WINDOWS=[90,300]
def square_stats(a):
    valid=np.isfinite(a);n=int(valid.sum());frac=n/a.size
    if frac<.8:return np.full(3,np.nan),frac
    z=a[valid].astype(float)
    return np.array([z.mean(),z.std(),np.mean(z>=5.)]),frac
def native_neighborhood(xy,r):
    item=arc.json_get(arc.ITEM_URL);service=item.get("url","").rstrip("/")
    need(service.lower()==arc.EXPECTED_SERVICE.lower(),"official canopy service")
    meta=arc.json_get(service);ti=meta["tileInfo"]
    desc=" ".join(str(item.get(k,"")) for k in ["title","description","snippet","accessInformation"]).lower()
    need("canopy" in desc and "2020" in desc and ("eth" in desc or "ecovision" in desc),"canopy product metadata")
    need("LERC" in ti["format"].upper() and meta.get("bandCount",1)==1,"one-band numerical LERC")
    nr,nc=int(ti["rows"]),int(ti["cols"]);wk=int(ti["spatialReference"].get("latestWkid",ti["spatialReference"].get("wkid",0)));wk=3857 if wk==102100 else wk
    need(wk in (3857,4326),"cache CRS")
    scale=111195 if wk==4326 else 1.
    lod=min(ti["lods"],key=lambda x:abs(float(x["resolution"])*scale-10))
    res=float(lod["resolution"]);lev=int(lod["level"]);need(5<=res*scale<=15,"native level unavailable")
    lat=float(np.median(xy[:,1]));co=math.cos(math.radians(lat))
    if wk==3857:
        x,y=Transformer.from_crs(4326,3857,always_xy=True).transform(xy[:,0],xy[:,1]);dx=dy=res*co
    else:x,y=xy.T;dx=res*111195*co;dy=res*111195
    need(2<=dx<=20 and 2<=dy<=20,"pixel size")
    gx=np.floor((np.asarray(x)-float(ti["origin"]["x"]))/res).astype(np.int64)
    gy=np.floor((float(ti["origin"]["y"])-np.asarray(y))/res).astype(np.int64)
    half={w:(max(0,int(round((w/dx-1)/2))),max(0,int(round((w/dy-1)/2)))) for w in WINDOWS}
    rx,ry=half[300];keys=set()
    for a,b in zip(gx,gy):
        for i in range((b-ry)//nr,(b+ry)//nr+1):
            for j in range((a-rx)//nc,(a+rx)//nc+1):keys.add((i,j))
    r.update(status="NATIVE_CACHE_REQUEST",item=arc.ITEM,service=service,title=item.get("title"),wkid=wk,level=lev,resolution=res,approx_pixel_m=[dx,dy],windows_pixels={str(k):[2*a+1,2*b+1] for k,(a,b) in half.items()},queries=len(xy),tiles_requested=len(keys))
    need(len(keys)<=2500,"native canopy tile budget")
    def fetch(k):
        try:
            raw=wall.get(service+f"/tile/{lev}/{k[0]}/{k[1]}",45)
            a=arc.decode(raw,nr,nc).astype(np.float32);return k,a,wall.sha(raw),len(raw),None
        except Exception as e:return k,None,None,0,type(e).__name__+":"+str(getattr(getattr(e,"response",None),"status_code",""))+":"+str(e)[:80]
    cache={};digests=[];errs=Counter();nbytes=0
    with ThreadPoolExecutor(max_workers=10) as pool:
        for k,a,d,b,e in pool.map(fetch,sorted(keys)):
            if a is not None:cache[k]=a;digests.append(f"{k[0]}:{k[1]}:{d}");nbytes+=b
            else:errs[e]+=1
    r.update(tiles_valid=len(cache),tile_error_counts=dict(errs),downloaded_bytes=nbytes,tile_manifest_sha256=wall.sha("\n".join(digests).encode()))
    need(bool(cache),"no native numeric tiles")
    data=np.full((len(xy),len(WINDOWS),3),np.nan);fraction=np.zeros((len(xy),len(WINDOWS)));pixel=np.full(len(xy),np.nan)
    check=0;max_error=0.
    chosen=set(np.linspace(0,len(xy)-1,min(128,len(xy)),dtype=int).tolist())
    for i,(a,b) in enumerate(zip(gx,gy)):
        x0,x1=a-rx,a+rx+1;y0,y1=b-ry,b+ry+1
        patch=np.full((2*ry+1,2*rx+1),np.nan,np.float32)
        for ty in range(y0//nr,(y1-1)//nr+1):
            for tx in range(x0//nc,(x1-1)//nc+1):
                tile=cache.get((ty,tx))
                if tile is None:continue
                l=max(x0,tx*nc);rr=min(x1,(tx+1)*nc);t=max(y0,ty*nr);bb=min(y1,(ty+1)*nr)
                patch[t-y0:bb-y0,l-x0:rr-x0]=tile[t-ty*nr:bb-ty*nr,l-tx*nc:rr-tx*nc]
        pixel[i]=patch[ry,rx]
        for j,w in enumerate(WINDOWS):
            xx,yy=half[w];p=patch[ry-yy:ry+yy+1,rx-xx:rx+xx+1]
            data[i,j],fraction[i,j]=square_stats(p)
        if i in chosen:
            xx,yy=half[90]
            def val(x,y):
                t=cache.get((y//nr,x//nc));return np.nan if t is None else float(t[y%nr,x%nc])
            scalar=np.array([val(a+x,b+y) for y in range(-yy,yy+1) for x in range(-xx,xx+1)])
            if np.isfinite(scalar).all():
                e=abs(scalar.mean()-data[i,0,0]);need(e<1e-10,"90m scalar replay");check+=1;max_error=max(max_error,e)
            q=val(a,b);need((np.isnan(q) and np.isnan(pixel[i])) or q==pixel[i],"pixel scalar replay")
    r.update(status="NATIVE_CACHE_COMPLETE",native_pixel_finite=float(np.isfinite(pixel).mean()),window_complete_fraction={str(w):float(np.isfinite(data[:,j]).all(1).mean()) for j,w in enumerate(WINDOWS)},finite_pixel_fraction_quantiles={str(w):np.quantile(fraction[:,j],[0,.1,.5,.9,1]).tolist() for j,w in enumerate(WINDOWS)},scalar_90m_complete_checks=check,scalar_90m_max_error=max_error,sample_sha256=wall.sha(data.tobytes()))
    return data,fraction
def prep_forest(d,prep,r):
    z=prep["grids"]["fixed"];n=len(d["ids"]);xy=d["xy"]
    centers=np.stack([v2.geocenter(xy[:,1],q["offset"]) for q in z["horizons"]],axis=1)
    q=np.concatenate([xy[:,1:2],xy[:,2:],centers],axis=1);u,inv=np.unique(q.reshape(-1,2),axis=0,return_inverse=True)
    native={};r["native"]=native;v,p=native_neighborhood(u,native);v=v[inv].reshape(n,7,2,3);p=p[inv].reshape(n,7,2)
    keep=prep["keep"];D,L,_=v8.geometry(d);X,Y=v9.inputs(d,D,d["dG"]);sets={"exact":X,"cell":z["X"]};F={};geo={}
    for j,w in enumerate(WINDOWS):
        start=v[:,0,j];exact=v[:,1:4,j];center=v[:,4:7,j]
        for name,end in [("exact",exact),("cell",center)]:
            S=np.broadcast_to(start[:,None,:],end.shape)
            ok=np.isfinite(S).all(-1)&np.isfinite(end).all(-1)
            F[(name,w)]={"start":S,"end":end,"complete":ok}
            geo[f"{name}_{w}"]={"start_complete":float(np.isfinite(start[keep]).all(1).mean()),"end_complete_by_horizon":np.isfinite(end[keep]).all(-1).mean(0).tolist(),"both_complete_by_horizon":ok[keep].mean(0).tolist(),"all_horizons_complete":int((ok.all(1)&keep).sum()),"mean_start_finite_pixel_fraction":float(p[keep,0,j].mean()),"mean_end_finite_pixel_fraction":p[keep,1:4,j].mean(0).tolist() if name=="exact" else p[keep,4:7,j].mean(0).tolist()}
        geo[f"mismatch_{w}"]=[]
        for h in range(3):
            good=keep&np.isfinite(exact[:,h]).all(1)&np.isfinite(center[:,h]).all(1)
            a=exact[good,h];b=center[good,h]
            if good.any():
                corr=[float(np.corrcoef(a[:,k],b[:,k])[0,1]) if len(a)>1 and a[:,k].std()>1e-10 and b[:,k].std()>1e-10 else None for k in range(3)]
                geo[f"mismatch_{w}"].append({"n":int(good.sum()),"rmse":np.sqrt(np.mean((a-b)**2,axis=0)).tolist(),"mae":np.mean(abs(a-b),axis=0).tolist(),"corr":corr})
            else:geo[f"mismatch_{w}"].append({"n":0})
    r["geometry"]=geo
    return sets,Y,F
def impute(X,forest,tr,ids):
    S=forest["start"];E=forest["end"];n=len(X)
    raw=np.concatenate([S,E],axis=2);a=raw[tr].reshape(-1,6);w=v1.wt(np.repeat(ids[tr],3));f=np.isfinite(a)
    denom=w@f;mean=np.divide(w@np.where(f,a,0.),denom,out=np.zeros(6),where=denom>0)
    vals=np.where(np.isfinite(raw),raw,mean)
    missing=np.stack([~np.isfinite(S).all(-1),~np.isfinite(E).all(-1)],axis=2).astype(float)
    D=np.concatenate([X,missing],axis=2);B=np.concatenate([D,vals[:,:,:3]],axis=2);M=np.concatenate([B,vals[:,:,3:4]],axis=2);F=np.concatenate([M,vals[:,:,4:]],axis=2)
    return {"C":X,"D":D,"B":B,"M":M,"F":F},{"train_mean":mean.tolist(),"train_observed_fraction":denom.tolist(),"unavailable_features":np.flatnonzero(denom==0).tolist()}
def fit_predict(d,X,Y,forest,tr,te,cell=None):
    ids=d["ids"];models,im=impute(X,forest,tr,ids);n=int(te.sum())
    scores={k:np.empty((n,3,len(MODELS))) for k in ["nll","mae","bin","below_exact","below_center"]}
    info={"imputation":im,"fits":{}}
    yb=np.searchsorted(v9.BINS,Y,side="right")-1
    for i,name in enumerate(MODELS):
        x=models[name];m=v9.fit_shared_rows(x,Y,ids,tr,[0,1,2],())
        info["fits"][name]={"gradient":m["gradient"],"standardized_slopes":m["b"][2:].tolist(),"clipped_test_fraction":float(np.mean(abs((x[te]-m["mu"])/m["sd"])>4))}
        for h in range(3):
            loc,sd=v9.spredict(m,x[te,h],U[h]);yy=Y[te,h]
            scores["nll"][:,h,i]=v9.nll(loc,sd,yy);scores["mae"][:,h,i]=abs(yy-loc)
            p=v9.probs(loc,sd);scores["bin"][:,h,i]=-np.log(p[np.arange(n),yb[te,h]])
            scores["below_exact"][:,h,i]=stdtr(4,(d["dG"][te,h]-loc)/sd)
            g=d["dG"][te,h] if cell is None else cell["G"][te,h]
            scores["below_center"][:,h,i]=stdtr(4,(g-loc)/sd)
    need(all(np.isfinite(x).all() for x in scores.values()),"held finite")
    return scores,info
def summarize(values,names,boot):
    def g(v):return {"gain":float(v.mean()),"interval":np.quantile(v[boot].mean(1),[.025,.975]).tolist(),"positive":int((v>0).sum()),"individuals":len(v)}
    mean=values.mean(1)
    return {"loss":dict(zip(names,mean.mean(0).tolist())),"by_horizon":{str(int(t)):dict(zip(names,values[:,h].mean(0).tolist())) for h,t in enumerate(H)},"gains":{a+"_minus_"+b:g(mean[:,names.index(a)]-mean[:,names.index(b)]) for a,b in CONTRASTS}}
def positive(x):return x["gain"]>0 and x["interval"][0]>0 and x["positive"]>=math.ceil(2*x["individuals"]/3)
def aggregation(d,Y,forest,store,held,target,mode,train_coverage,horiz,primary):
    ids=d["ids"];cov=float(held.sum()/target.sum()) if target.any() else 0.
    if not held.any():return {"status":"SUPPORT_STOP","coverage":cov,"anchors":0,"individuals":0}
    uid=sorted(set(ids[held]));groups=[held&(ids==i) for i in uid]
    avg=lambda x:np.array([x[g].mean(0) for g in groups])
    rng=np.random.default_rng(20261203);boot=rng.integers(len(uid),size=(1999,len(uid)))
    support=(cov==1 if mode=="individual" else cov>=.7 and len(uid)>=5) and int(target.sum())>=150 and len(set(ids[target]))>=8
    metric={k:summarize(avg(store[k]),MODELS,boot) for k in ["nll","mae","bin"]}
    if horiz is not None:
        metric["joint"]=summarize(avg(store["bin"]+horiz[:,:,None]),MODELS,boot)
        for k,v in metric["bin"]["gains"].items():need(abs(v["gain"]-metric["joint"]["gains"][k]["gain"])<1e-12,"joint increment")
    tc=avg(forest["complete"]).mean(0)
    coverage_ok=bool((tc>=.8-1e-12).all() and min(train_coverage)>=.8-1e-12)
    gg=metric[primary]["gains"];passed=support and coverage_ok and positive(gg["B_minus_F"]) and positive(gg["C_minus_F"])
    return {"status":"SCORED" if support else "SCORED_SUPPORT_LIMITED","anchors":int(held.sum()),"individuals":len(uid),"coverage":cov,"train_complete_min_by_fold":min(train_coverage),"test_complete_by_horizon":tc.tolist(),"feature_coverage_gate":coverage_ok,"scores":metric,"endpoint_forest_gate":bool(passed),"shape_increment_gate":bool(passed and positive(gg["M_minus_F"])),"observed_below_exact":avg(Y<d["dG"]).mean(0).tolist(),"predicted_below_exact":avg(store["below_exact"]).mean(0).tolist(),"predicted_below_center":avg(store["below_center"]).mean(0).tolist()}
def evaluate(d,prep,sets,Y,F,old):
    ids=d["ids"];keep=prep["keep"];z=prep["grids"]["fixed"];out={}
    combos=[(name,w) for name in ["exact","cell"] for w in [300,90]]
    for mode,ff in v7.folds(d).items():
        held=np.zeros(len(ids),bool);store={};horiz=np.full((len(ids),3),np.nan);rows=[];stops=Counter();train_cov={k:[] for k in combos}
        for f,(tr,te) in enumerate(ff):
            tr=tr&keep;te=te&keep
            if tr.sum()<50 or te.sum()<10 or len(set(ids[tr]))<5:stops["support"]+=1;continue
            need(not (held&te).any() and not set(ids[tr]).intersection(ids[te]),"holdout leakage")
            try:
                rr={}
                for k in combos:
                    name,w=k;rr[k]=fit_predict(d,sets[name],Y,F[k],tr,te,z if name=="cell" else None)
                hh=[]
                for h,q in enumerate(z["horizons"]):
                    m=v10.horizontal_fit(q["grid"],prep["v"][tr,h],q["cell"][tr],prep["theta"][tr],ids[tr])
                    hh.append(v10.h_predict(q["grid"],m,prep["theta"][te],q["cell"][te])[:,2])
                h=np.column_stack(hh)
            except ValueError as e:stops[str(e)[:140]]+=1;continue
            held[te]=True;horiz[te]=h;info={}
            for k,(values,details) in rr.items():
                if k not in store:store[k]={name:np.full((len(ids),*a.shape[1:]),np.nan) for name,a in values.items()}
                for name,a in values.items():store[k][name][te]=a
                cc=v1.wt(ids[tr])@F[k]["complete"][tr];train_cov[k].extend(cc.tolist())
                info[f"{k[0]}_{k[1]}"]={"train_complete_by_horizon":cc.tolist(),**details}
            rows.append({"fold":f,"train":int(tr.sum()),"test":int(te.sum()),"train_individuals":len(set(ids[tr])),"test_individuals":len(set(ids[te])),"models":info})
        if not held.any():out[mode]={"status":"SUPPORT_STOP","coverage":0.,"stops":dict(stops),"folds":rows};continue
        prev=old["validation"][mode];same=prev.get("anchors")==int(held.sum()) and [x["fold"] for x in rows]==[x["fold"] for x in prev.get("folds",[])]
        replay={"same_support":same}
        if same:
            w=v1.wt(ids[held]);e=max(abs(float(w@horiz[held,i])-prev["grids"]["fixed"]["horizontal"]["by_horizon"][str(int(t))]["R"]) for i,t in enumerate(H));replay["max_error"]=e;need(e<1e-10,"V10 horizontal replay")
        result={}
        for k in combos:
            name,w=k;primary="nll" if name=="exact" else "bin";horizontal=horiz if name=="cell" else None
            o=aggregation(d,Y,F[k],store[k],held,keep,mode,train_cov[k],horizontal,primary)
            complete=keep&F[k]["complete"].all(1);cnt=Counter(ids[complete]);complete&=np.isin(ids,[i for i,n in cnt.items() if n>=10])
            sub=aggregation(d,Y,F[k],store[k],held&complete,complete,mode,train_cov[k],horizontal,primary)
            result[f"{name}_{w}"]={"all":o,"complete_subset":sub,"complete_target_anchors":int(complete.sum()),"complete_target_individuals":len(set(ids[complete])),"primary_metric":primary}
        out[mode]={"status":"COMPLETE","anchors":int(held.sum()),"individuals":len(set(ids[held])),"coverage":float(held.sum()/keep.sum()),"V10_R_replay":replay,"settings":result,"folds":rows,"stops":dict(stops)}
    return out
def overall(r):
    passed=True
    for mode in ["individual","joint"]:
        a=r.get(mode,{}).get("settings",{})
        for name in ["exact","cell"]:
            p=a.get(name+"_300",{});q=a.get(name+"_90",{})
            if not p.get("all",{}).get("endpoint_forest_gate",False):passed=False
            for s in [p.get("complete_subset",{}),q.get("all",{}),q.get("complete_subset",{})]:
                if s.get("status")!="SCORED":continue
                g=s["scores"]["nll" if name=="exact" else "bin"]["gains"]
                if min(g["B_minus_F"]["gain"],g["C_minus_F"]["gain"])<=0:passed=False
    return bool(passed)
def selftest():
    a=np.array([[0.,5.,10.],[15.,20.,25.],[30.,35.,40.]])
    z,p=square_stats(a);need(np.allclose(z,[20.,np.std(a),8/9]) and p==1,"canopy stats")
    a[0,:2]=np.nan;z,p=square_stats(a);need(np.isnan(z).all() and p<.8,"missing rule")
    rng=np.random.default_rng(44);n=30;X=rng.normal(size=(n,3,8));S=np.ones((n,3,3));E=S.copy();E[:3,:,0]=np.nan;S[20:,:,0]=999.;tr=np.arange(n)<20
    m,im=impute(X,{"start":S,"end":E},tr,np.repeat(np.arange(10),3))
    need(im["train_mean"][0]==1 and np.all(m["F"][:3,:,13]==1) and np.isfinite(m["F"]).all(),"train imputation")
    return {"window_check":True,"train_only_imputation":True}
def main():
    p=argparse.ArgumentParser();p.add_argument("--panel",choices=PANELS,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    r={"panel":a.panel,"status":"START","estimand":"conditional GPS recorded endpoint height, native canopy-neighborhood proxies"}
    try:
        r["synthetic"]=selftest();s=next(x for x in json.loads((v1.SRC/"sources.json").read_text())["sources"] if x["id"]==a.panel)
        sr={};d,st=v7.prep(s,sr);need(d is not None,"V7 prep "+st)
        old7=json.loads((v1.HERE/("v7_"+a.panel+"_receipt.json")).read_text());old=json.loads((v1.HERE/("v10_"+a.panel+"_receipt.json")).read_text())
        need(sr["raw_sha256"]==old7["raw_sha256"]==old["raw_sha256"] and sr["anchor_attrition"]==old7["anchor_attrition"] and len(d["ids"])==old7["eligible_anchors"] and len(set(d["ids"]))==old7["eligible_individuals"] and np.max(abs(np.asarray(sr["delta_terrain_sd_m"])-old7["delta_terrain_sd_m"]))<1e-8,"source replay")
        ss={};prep,st=v10.prep_cells(d,ss);need(prep is not None,"V10 prep "+st)
        need(int(prep["keep"].sum())==old["common_support"]["eligible_anchors"] and len(set(d["ids"][prep["keep"]]))==old["common_support"]["eligible_individuals"],"V10 roster replay")
        r.update(source_replay=True,raw_sha256=sr["raw_sha256"],anchors=int(prep["keep"].sum()),individuals=len(set(d["ids"][prep["keep"]])))
        fr={};r["forest"]=fr;sets,Y,F=prep_forest(d,prep,fr)
        r["validation"]=evaluate(d,prep,sets,Y,F,old);r["primary_gate"]=overall(r["validation"]);r["status"]="VERTICAL_CANOPY_COMPLETE"
    except Exception as e:r.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__,reason=str(e)[:220])
    def scalar(x):
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x).__name__)
    payload=json.dumps(r,allow_nan=False,default=scalar);(a.out/"receipt.json").write_text(payload+"\n",encoding="utf8")
    # compact stdout, full receipts available in artifact; retain all score summaries and folds without per-fit arrays.
    small=json.loads(payload)
    for q in small.get("validation",{}).values():
        for f in q.get("folds",[]):f.pop("models",None)
    print("GPS_3D_V12_RESULT "+json.dumps(small,allow_nan=False),flush=True)
if __name__=="__main__":main()

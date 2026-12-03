#!/usr/bin/env python3
"""V14 endpoint-local, incomplete-horizon GEDI conditional elevation validation."""
import argparse,json,math
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.optimize import minimize
import v13_gedi_profile as g13
v10=g13.v10;v9=g13.v9;v7=g13.v7;v8=g13.v8;v1=g13.v1;v2=g13.v2;need=g13.need
H=v9.H;U=v9.U;BINS=v9.BINS;MODELS=g13.MODELS;CONTRASTS=g13.CONTRASTS
PANELS=["hypsignathus","phyllostomus_2023"]
def wt(ids,hh):
    cc=Counter(zip(ids,hh));groups={}
    for i,h in cc:groups.setdefault(i,set()).add(h)
    w=np.array([1/(len(groups)*len(groups[i])*cc[i,h]) for i,h in zip(ids,hh)])
    need(abs(w.sum()-1)<1e-12,"ragged weights")
    return w
def fit(x,y,u,ids,hh):
    w=wt(ids,hh);mu=w@x;sd=np.sqrt(w@((x-mu)**2));sd[sd<1e-9]=1
    X=v9.design(x,u,mu,sd,());V=np.column_stack([(1-u)/2,(1+u)/2])
    b=np.linalg.lstsq(X*np.sqrt(w)[:,None],y*np.sqrt(w),rcond=1e-9)[0]
    ls=np.log(np.clip(np.median(abs(y-X@b))*1.5,10,500))
    opt=minimize(lambda z:v9.objective(z,X,V,y,w),np.r_[b,ls,ls],jac=True,method="L-BFGS-B",bounds=[(None,None)]*len(b)+[(np.log(5),np.log(1000))]*2,options={"maxiter":2000,"ftol":1e-12,"gtol":1e-7})
    need(opt.success and np.isfinite(opt.x).all(),"optimizer")
    _,grad=v9.objective(opt.x,X,V,y,w)
    for j in [-2,-1]:
        if opt.x[j]<=np.log(5)+1e-7:grad[j]=min(0,grad[j])
        if opt.x[j]>=np.log(1000)-1e-7:grad[j]=max(0,grad[j])
    e=float(np.max(abs(grad)));need(e<.002,"gradient")
    return {"mu":mu,"sd":sd,"b":opt.x[:-2],"ls":opt.x[-2:],"interaction":(),"gradient":e}
def support(d,good,prep,pix,inv,r):
    n=len(d["ids"]);a=good[inv].reshape(n,3)&prep["keep"][:,None]
    ids=d["ids"];keep=np.zeros_like(a)
    for i in sorted(set(ids)):
        k=ids==i;q=a[k]
        if q.any(1).sum()>=10 and (q.sum(0)>=5).all():keep[k]=q
    px=pix[inv].reshape(n,3,2);eligible=keep.any(1)
    r.update(raw_endpoints=int(a.sum()),raw_anchors=int(a.any(1).sum()),raw_individuals=len(set(ids[a.any(1)])),eligible_endpoints=int(keep.sum()),eligible_anchors=int(eligible.sum()),eligible_individuals=len(set(ids[eligible])),by_horizon_raw=a.sum(0).tolist(),by_horizon_eligible=keep.sum(0).tolist(),eligible_unique_pixels=len(np.unique(px[keep],axis=0)),raw_unique_pixels=len(np.unique(px[a],axis=0)),retained_anchor_fraction=float(eligible.sum()/prep["keep"].sum()),by_individual_anchor_counts=sorted(Counter(ids[eligible]).values()))
    return keep
def summaries(loss,ids,hh,held,boot):
    uid=sorted(set(ids[held]));A=[];by=[]
    for i in uid:
        z=[]
        for h in range(3):
            q=held&(ids==i)&(hh==h)
            z.append(loss[q].mean(0) if q.any() else np.full(4,np.nan))
        z=np.array(z);A.append(np.nanmean(z,axis=0));by.append(z)
    A=np.array(A);by=np.array(by)
    def g(x):return {"gain":float(x.mean()),"interval":np.quantile(x[boot].mean(1),[.025,.975]).tolist(),"positive":int((x>0).sum()),"individuals":len(x)}
    bh={}
    for h,t in enumerate(H):
        ok=np.isfinite(by[:,h,0]);bh[str(int(t))]={"individuals":int(ok.sum()),"loss":dict(zip(MODELS,by[ok,h].mean(0).tolist())) if ok.any() else None}
    return {"loss":dict(zip(MODELS,A.mean(0).tolist())),"gains":{a+"_minus_"+b:g(A[:,MODELS.index(a)]-A[:,MODELS.index(b)]) for a,b in CONTRASTS},"by_horizon":bh}
def evaluate(d,feat,mask):
    D,_,_=v8.geometry(d);X,Y=v9.inputs(d,D,d["dG"]);n=len(d["ids"]);ids=np.repeat(d["ids"],3);hh=np.tile(np.arange(3),n);uu=U[hh]
    y=Y.ravel();yb=np.searchsorted(BINS,y,side="right")-1;F=feat.reshape(n*3,6);base=X.reshape(n*3,8)
    xh=np.column_stack([base,F[:,0]]);xa=np.column_stack([xh,F[:,1:3]]);xv=np.column_stack([xa,F[:,3:]])
    XX={"C":base,"H":xh,"A":xa,"V":xv};keep=mask.ravel();out={}
    for mode,ff in v7.folds(d).items():
        held=np.zeros(n*3,bool);V=np.full((n*3,4),np.nan);B=V.copy();rows=[];stops=Counter()
        for f,(t0,e0) in enumerate(ff):
            tr=np.repeat(t0,3)&keep;te=np.repeat(e0,3)&keep
            nt=int(tr.reshape(n,3).any(1).sum());ne=int(te.reshape(n,3).any(1).sum())
            if nt<50 or ne<10 or len(set(ids[tr]))<5:stops["support"]+=1;continue
            need(not (held&te).any() and not set(ids[tr]).intersection(ids[te]),"leakage")
            try:
                val=np.empty((te.sum(),4));bins=val.copy();co={}
                for j,(name,x) in enumerate(XX.items()):
                    need(np.isfinite(x[tr]).all() and np.isfinite(x[te]).all(),"finite profile")
                    m=fit(x[tr],y[tr],uu[tr],ids[tr],hh[tr]);loc,sd=v9.spredict(m,x[te],uu[te])
                    val[:,j]=v9.nll(loc,sd,y[te]);bins[:,j]=-np.log(v9.probs(loc,sd)[np.arange(te.sum()),yb[te]])
                    co[name]={"standardized_slopes":m["b"][2:].tolist(),"gradient":m["gradient"],"test_clip_fraction":float(np.mean(abs((x[te]-m["mu"])/m["sd"])>4))}
                need(np.isfinite(val).all() and np.isfinite(bins).all(),"finite score")
            except ValueError as e:stops[str(e)[:120]]+=1;continue
            V[te]=val;B[te]=bins;held[te]=True
            rows.append({"fold":f,"train_anchors":nt,"test_anchors":ne,"train_endpoints":int(tr.sum()),"test_endpoints":int(te.sum()),"train_individuals":len(set(ids[tr])),"test_individuals":len(set(ids[te])),"coefficients":co})
        if not held.any():out[mode]={"status":"SUPPORT_STOP","stops":dict(stops),"coverage_anchors":0.,"coverage_endpoints":0.};continue
        u=sorted(set(ids[held]));rng=np.random.default_rng(20261203);boot=rng.integers(len(u),size=(1999,len(u)))
        na=int(held.reshape(n,3).any(1).sum());ca=na/int(mask.any(1).sum());ce=float(held.sum()/keep.sum());ok=ca==ce==1 if mode=="individual" else ca>=.7 and ce>=.7 and len(u)>=5
        scores={"nll":summaries(V,ids,hh,held,boot),"bin":summaries(B,ids,hh,held,boot)}
        def positive(g):return g["gain"]>0 and g["interval"][0]>0 and g["positive"]>=math.ceil(2*g["individuals"]/3)
        gate=ok and all(positive(scores["nll"]["gains"][a]) for a in ["A_minus_V","C_minus_V"])
        out[mode]={"status":"SCORED" if ok else "SCORED_SUPPORT_LIMITED","anchors":na,"endpoints":int(held.sum()),"individuals":len(u),"coverage_anchors":ca,"coverage_endpoints":ce,"scores":scores,"gate":bool(gate),"folds":rows,"stops":dict(stops)}
    return out
def selftest():
    ids=np.array(["a","a","a","b","b","b","b"]);hh=np.array([0,0,1,0,1,1,2]);w=wt(ids,hh)
    need(np.allclose(w,[.125,.125,.25,1/6,1/12,1/12,1/6]),"equal animal/horizon weights")
    rng=np.random.default_rng(29);n=300;x=rng.normal(size=(n,4));hh=np.tile(np.arange(3),100);ids=np.repeat(np.arange(20),15);y=30*x[:,0]+rng.standard_t(4,n)*8;u=U[hh]
    m=fit(x,y,u,ids,hh);ww=wt(ids,hh);X=v9.design(x,u,m["mu"],m["sd"],());V=np.column_stack([(1-u)/2,(1+u)/2]);t=np.r_[m["b"],m["ls"]];_,g=v9.objective(t,X,V,y,ww);fd=[]
    for j in range(len(t)):
        e=np.zeros(len(t));e[j]=1e-5;fd.append((v9.objective(t+e,X,V,y,ww)[0]-v9.objective(t-e,X,V,y,ww)[0])/2e-5)
    err=float(np.max(abs(g-fd)));need(err<1e-7 and m["b"][2]>20,"weighted gradient/sign")
    return {"gradient_error":err,"ragged_weights":True}
def main():
    p=argparse.ArgumentParser();p.add_argument("--panel",choices=PANELS,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    r={"panel":a.panel,"status":"START","estimand":"conditional recorded elevation at exact endpoint with GEDI profile, not V13 complete trajectory support"}
    try:
        r["synthetic"]=selftest();s=next(x for x in json.loads((v1.SRC/"sources.json").read_text())["sources"] if x["id"]==a.panel)
        sr={};d,st=v7.prep(s,sr);need(d is not None,"V7 "+st)
        old=json.loads((v1.HERE/("v13_"+a.panel+"_receipt.json")).read_text());old7=json.loads((v1.HERE/("v7_"+a.panel+"_receipt.json")).read_text())
        old10=json.loads((v1.HERE/("v10_"+a.panel+"_receipt.json")).read_text())
        need(old["source_replay"],"V13 source replay")
        need(sr["raw_sha256"]==old10["raw_sha256"]==old7["raw_sha256"] and sr["anchor_attrition"]==old7["anchor_attrition"] and len(d["ids"])==old["anchors"] and len(set(d["ids"]))==old["individuals"] and np.max(abs(np.asarray(sr["delta_terrain_sd_m"])-old7["delta_terrain_sd_m"]))<1e-8,"source replay")
        ss={};prep,st=v10.prep_cells(d,ss);need(prep is not None,"V10 "+st);need(int(prep["keep"].sum())==old["anchors"],"V10 roster")
        r.update(raw_sha256=sr["raw_sha256"],source_replay=True,original_anchors=len(d["ids"]),original_individuals=len(set(d["ids"])))
        xy,inv=np.unique(d["xy"][:,2:].reshape(-1,2),axis=0,return_inverse=True);rr={};r["gedi"]=rr;raw,pix=g13.fetch_profiles(xy,rr)
        # Exact raster IDs pinned against V13, not a replacement product.
        need(rr["selected"]==old["gedi"]["selected"],"V13 source identity")
        feat,good,_=g13.profile(raw,10);q={};mask=support(d,good,prep,pix,inv,q);r["support"]=q
        if q["eligible_anchors"]<150 or q["eligible_individuals"]<8:r["status"]="ENDPOINT_SUPPORT_STOP"
        else:
            r["validation"]=evaluate(d,feat[inv].reshape(len(d["ids"]),3,6),mask);r["gate"]=all(r["validation"].get(k,{}).get("gate",False) for k in ["individual","joint"]);r["status"]="ENDPOINT_PROFILE_COMPLETE"
    except Exception as e:r.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__,reason=str(e)[:180] if isinstance(e,ValueError) and "://" not in str(e) else "source-stage stop")
    def scalar(x):
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x).__name__)
    payload=json.dumps(r,allow_nan=False,default=scalar);(a.out/"receipt.json").write_text(payload+"\n",encoding="utf8");print("GPS_3D_V14_RESULT "+payload,flush=True)
if __name__=="__main__":main()

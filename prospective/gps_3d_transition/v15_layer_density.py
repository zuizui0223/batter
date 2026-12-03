#!/usr/bin/env python3
"""V15 stratum-specific GEDI tilt: latent scenarios versus observed t4 on V14 roster."""
import argparse,json,math
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.special import ndtr,logsumexp,softmax
import v14_endpoint_profile as v14
g13=v14.g13;v10=v14.v10;v9=v14.v9;v7=v14.v7;v8=v14.v8;v1=v14.v1;need=v14.need
LB=np.r_[np.arange(0.,81.,5.),100.,150.,200.,300.,500.,1000.,2000.]
OB=v9.BINS;K=len(LB)-1;J=len(OB)-1;MID=(LB[:-1]+LB[1:])/2;WIDTH=np.diff(LB)
TILT=np.log1p(MID);TILT=(TILT-TILT.mean())/TILT.std()
REF=.9*(-np.diff(np.exp(-LB/100)))+.1*(-np.diff(np.exp(-LB/500)));REF/=REF.sum();LOGREF=np.log(REF)
SIGMAS=[30.,15.,60.];NAMES=["O","L","F"]
def obs_density(y,sigma):
    y=np.asarray(y,float)[:,None]
    out=np.zeros((len(y),K))
    for w,s in [(.9,sigma),(.1,4*sigma)]:
        a=(y-LB[:-1])/s;b=(y-LB[1:])/s
        d=np.where(b>0,ndtr(-b)-ndtr(-a),ndtr(a)-ndtr(b))
        out+=w*np.maximum(d,0)/WIDTH
    need(np.isfinite(out).all() and (out>=0).all(),"density")
    return np.maximum(out,1e-300),int((out.max(1)==0).sum())
def kernel(sigma):
    def cdf(y,s):
        if np.isneginf(y):return np.zeros(K)
        if np.isposinf(y):return np.ones(K)
        a=(y-LB[:-1])/s;b=(y-LB[1:])/s
        def A(x):return x*ndtr(x)+np.exp(-x*x/2)/np.sqrt(2*np.pi)
        return np.clip(s*(A(a)-A(b))/WIDTH,0,1)
    q=sum(w*np.diff(np.array([cdf(y,s) for y in OB]),axis=0) for w,s in [(.9,sigma),(.1,4*sigma)])
    need(q.min()>=-1e-10,"kernel negative");q=np.maximum(q,0);q/=q.sum(0)
    need(np.max(abs(q.sum(0)-1))<1e-12,"kernel mass")
    return q
def exposure(p,mean):
    return np.column_stack([(p-mean)/.1,np.zeros((len(p),K-16))])
def unpack(theta,d,with_profile):
    a=np.r_[theta[:K-1],0.]
    b=theta[K-1:K-1+d]
    gamma=theta[-1] if with_profile else 0.
    return a,b,gamma
def obj(theta,X,D,logk,w,with_profile):
    a,b,gamma=unpack(theta,X.shape[1],with_profile)
    eta=LOGREF[None,:]+a[None,:]+(X@b)[:,None]*TILT[None,:]-gamma*D
    lq=eta-logsumexp(eta,axis=1,keepdims=True);ll=logsumexp(lq+logk,axis=1)
    p=np.exp(lq);post=np.exp(lq+logk-ll[:,None]);r=w[:,None]*(p-post)
    val=-float(w@ll)+.001*float(a@a)+.005*float(b@b)+.005*gamma**2
    grad=np.r_[r.sum(0)[:-1]+.002*a[:-1],X.T@(r@TILT)+.01*b]
    if with_profile:grad=np.r_[grad,-np.sum(r*D)+.01*gamma]
    return val,grad
def learn(X,D,density,w,with_profile,initial=None):
    d=X.shape[1];n=K-1+d
    x0=np.zeros(n+int(with_profile)) if initial is None else np.r_[initial,0.]
    logk=np.log(density);fun=lambda z:obj(z,X,D,logk,w,with_profile)
    opt=minimize(fun,x0,jac=True,method="L-BFGS-B",bounds=[(None,None)]*n+([(-5,5)] if with_profile else []),options={"maxiter":1200,"ftol":1e-12,"gtol":1e-8})
    need(opt.success and np.isfinite(opt.x).all(),"latent optimizer")
    _,g=fun(opt.x)
    if with_profile and opt.x[-1]<=-5+1e-7:g[-1]=min(g[-1],0)
    if with_profile and opt.x[-1]>=5-1e-7:g[-1]=max(g[-1],0)
    e=float(np.max(abs(g)));need(e<.001,"latent gradient")
    return opt.x,e
def predict(theta,X,D,density,ker,with_profile):
    a,b,gamma=unpack(theta,X.shape[1],with_profile)
    lq=LOGREF[None,:]+a[None,:]+(X@b)[:,None]*TILT[None,:]-gamma*D;lq-=logsumexp(lq,axis=1,keepdims=True)
    p=np.exp(lq);obs=p@ker.T
    need(np.max(abs(p.sum(1)-1))<1e-12 and np.max(abs(obs.sum(1)-1))<1e-12,"normalization")
    return -logsumexp(lq+np.log(density),axis=1),obs,p
def selftest():
    # Known layer tilt: independently varying smooth profile amplitude, explicit observation noise.
    rng=np.random.default_rng(1501);n=1800;X=rng.normal(size=(n,2));w=np.full(n,1/n)
    amp=rng.uniform(.02,.35,size=(n,1));p=amp*np.exp(-((MID[:16]-25)/18)**2)[None,:]
    D=exposure(p,w@p);theta=np.zeros(K-1+2+1);theta[K-1:K+1]=[.25,-.15];theta[-1]=1.5
    eta=LOGREF[None,:]+(X@theta[K-1:K+1])[:,None]*TILT[None,:]-theta[-1]*D
    q=softmax(eta,axis=1);k=np.array([rng.choice(K,p=r) for r in q]);h=LB[k]+rng.random(n)*WIDTH[k]
    y=h+rng.normal(size=n)*np.where(rng.random(n)<.9,15.,60.);den,_=obs_density(y,15)
    L,e=learn(X,D,den,w,False);F,e2=learn(X,D,den,w,True,L)
    need(F[-1]>.15,"synthetic positive tilt recovery")
    f=lambda z:obj(z,X,D,np.log(den),w,True)
    _,g=f(F);fd=[]
    for j in range(len(F)):
        d=np.zeros(len(F));d[j]=1e-5;fd.append((f(F+d)[0]-f(F-d)[0])/2e-5)
    err=float(np.max(abs(g-fd)));need(err<1e-7,"gradient finite difference")
    from scipy.integrate import quad
    # numerical integration of convolved density for representative latent bin
    error=0.
    for sigma in SIGMAS:
        ker=kernel(sigma)
        for j in [0,5,15,K-1]:
            edges=[-np.inf,LB[j]-4*sigma,LB[j],LB[j+1],LB[j+1]+4*sigma,np.inf]
            integral=sum(quad(lambda z:obs_density([z],sigma)[0][0,j],a,b,epsabs=1e-10,limit=300)[0] for a,b in zip(edges[:-1],edges[1:]))
            error=max(error,abs(integral-1))
        predict(F,X[:10],D[:10],obs_density(y[:10],sigma)[0],ker,True)
    need(error<1e-6,"continuous density integral")
    return {"gradient_error":err,"synthetic_gamma_true":1.5,"synthetic_gamma_fit":float(F[-1]),"density_integral_error":error}
def summary(loss,ids,hh,held,boot):
    u=sorted(set(ids[held]));rows=[];by=[]
    for who in u:
        q=[]
        for i in range(3):
            k=held&(ids==who)&(hh==i)
            q.append(loss[k].mean(0) if k.any() else np.full(loss.shape[1],np.nan))
        q=np.asarray(q);rows.append(np.nanmean(q,axis=0));by.append(q)
    a=np.asarray(rows);b=np.asarray(by)
    def gain(v):return {"gain":float(v.mean()),"interval":np.quantile(v[boot].mean(1),[.025,.975]).tolist(),"positive":int((v>0).sum()),"individuals":len(v)}
    return {"loss":dict(zip(NAMES,a.mean(0).tolist())),"gains":{"L_minus_F":gain(a[:,1]-a[:,2]),"O_minus_F":gain(a[:,0]-a[:,2]),"O_minus_L":gain(a[:,0]-a[:,1])},"by_horizon":{str(int(t)):{"individuals":int(np.isfinite(b[:,i,0]).sum()),"loss":dict(zip(NAMES,np.nanmean(b[:,i],axis=0).tolist())) if np.isfinite(b[:,i,0]).any() else None} for i,t in enumerate(v9.H)}}
def evaluate(d,feat,pavd,mask,old):
    D,_,_=v8.geometry(d);x,Y=v9.inputs(d,D,d["dG"]);n=len(d["ids"]);ids=np.repeat(d["ids"],3);hh=np.tile(np.arange(3),n);u=v9.U[hh];k=mask.ravel()
    y0=Y.ravel();dg=d["dG"].ravel();y=y0-dg;yb=np.searchsorted(OB,y,side="right")-1
    F=feat.reshape(n*3,6);P=pavd.reshape(n*3,16);X=np.column_stack([x.reshape(n*3,8),F[:,:3]])
    need(np.isfinite(X[k]).all() and np.isfinite(P[k]).all(),"eligible feature")
    r={"observed_height_quantiles":np.quantile(y[k],[0,.05,.5,.95,1]).tolist(),"negative_count":int((y[k]<0).sum()),"negative_fraction_individual_horizon_equal":float(v14.wt(ids[k],hh[k])@(y[k]<0)),"settings":{}}
    den={s:obs_density(y,s) for s in SIGMAS};ker={s:kernel(s) for s in SIGMAS}
    r["density_zero_row_counts"]={str(int(s)):den[s][1] for s in SIGMAS}
    for mode,ff in v7.folds(d).items():
        held=np.zeros(n*3,bool);stops=Counter();rows=[]
        store={s:{m:np.full((n*3,3),np.nan) for m in ["nll","bin","negative"]} for s in SIGMAS}
        lm={s:np.full((n*3,2,2),np.nan) for s in SIGMAS}
        for i,(tr0,te0) in enumerate(ff):
            tr=np.repeat(tr0,3)&k;te=np.repeat(te0,3)&k
            nt=int(tr.reshape(n,3).any(1).sum());ne=int(te.reshape(n,3).any(1).sum())
            if nt<50 or ne<10 or len(set(ids[tr]))<5:stops["support"]+=1;continue
            need(not (held&te).any() and not set(ids[tr]).intersection(ids[te]),"leakage")
            try:
                w=v14.wt(ids[tr],hh[tr]);mu=w@np.column_stack([X[tr],u[tr]]);sd=np.sqrt(w@((np.column_stack([X[tr],u[tr]])-mu)**2));sd[sd<1e-9]=1
                xt=np.clip((np.column_stack([X[tr],u[tr]])-mu)/sd,-4,4)
                xe=np.clip((np.column_stack([X[te],u[te]])-mu)/sd,-4,4)
                pm=w@P[tr];dt=exposure(P[tr],pm);de=exposure(P[te],pm)
                O=v14.fit(X[tr],y0[tr],u[tr],ids[tr],hh[tr]);loc,scale=v9.spredict(O,X[te],u[te]);loc-=dg[te]
                pO=v9.probs(loc,scale);o=v9.nll(loc,scale,y[te]);bo=-np.log(pO[np.arange(te.sum()),yb[te]])
                ss={};vals={}
                for sigma in SIGMAS:
                    dens=den[sigma][0];L,g=learn(xt,dt,dens[tr],w,False);F0,gf=learn(xt,dt,dens[tr],w,True,L)
                    a,pl,ql=predict(L,xe,de,dens[te],ker[sigma],False);b,pf,qf=predict(F0,xe,de,dens[te],ker[sigma],True)
                    obs=np.column_stack([pO[:,:3].sum(1),pl[:,:3].sum(1),pf[:,:3].sum(1)])
                    bin0=np.column_stack([bo,-np.log(np.maximum(pl[np.arange(te.sum()),yb[te]],1e-300)),-np.log(np.maximum(pf[np.arange(te.sum()),yb[te]],1e-300))])
                    v=np.column_stack([o,a,b]);latent=np.stack([np.column_stack([ql[:,:16].sum(1),ql@MID]),np.column_stack([qf[:,:16].sum(1),qf@MID])],axis=1)
                    need(np.isfinite(v).all() and np.isfinite(bin0).all() and np.isfinite(obs).all(),"scores finite")
                    vals[sigma]=(v,bin0,obs,latent)
                    ss[str(int(sigma))]={"gamma":float(F0[-1]),"max_gradient":max(g,gf),"gamma_at_bound":bool(abs(F0[-1])>=5-1e-7)}
            except ValueError as e:stops[str(e)[:150]]+=1;continue
            for sigma,(v,b,ob,lat) in vals.items():
                store[sigma]["nll"][te]=v;store[sigma]["bin"][te]=b;store[sigma]["negative"][te]=ob;lm[sigma][te]=lat
            held[te]=True;rows.append({"fold":i,"train_anchors":nt,"test_anchors":ne,"train_endpoints":int(tr.sum()),"test_endpoints":int(te.sum()),"train_individuals":len(set(ids[tr])),"test_individuals":len(set(ids[te])),"settings":ss})
        if not held.any():r["settings"][mode]={"status":"SUPPORT_STOP","stops":dict(stops)};continue
        ni=len(set(ids[held]));na=int(held.reshape(n,3).any(1).sum());ca=na/int(mask.any(1).sum());ce=float(held.sum()/k.sum());support=(ca==ce==1 if mode=="individual" else ca>=.7 and ce>=.7 and ni>=5)
        rng=np.random.default_rng(20261203);boot=rng.integers(ni,size=(1999,ni));w=v14.wt(ids[held],hh[held]);sets={}
        def pos(g):return g["gain"]>0 and g["interval"][0]>0 and g["positive"]>=math.ceil(2*ni/3)
        oldv=old["validation"][mode];same=oldv.get("endpoints")==int(held.sum()) and [f["fold"] for f in rows]==[f["fold"] for f in oldv.get("folds",[])]
        replay=None
        for sigma in SIGMAS:
            a=store[sigma];s=str(int(sigma));sc={m:summary(a[m],ids,hh,held,boot) for m in ["nll","bin"]}
            if same:
                replay=abs(sc["nll"]["loss"]["O"]-oldv["scores"]["nll"]["loss"]["A"])
            gam=[f["settings"][s]["gamma"] for f in rows]
            sets[s]={"scores":sc,"gamma_by_fold":gam,"gamma_positive_all_folds":bool(min(gam)>0),"predicted_negative":dict(zip(NAMES,(w@a["negative"][held]).tolist())),"latent_scenario":{"L":{"mass_0_80":float(w@lm[sigma][held,0,0]),"mean_m":float(w@lm[sigma][held,0,1])},"F":{"mass_0_80":float(w@lm[sigma][held,1,0]),"mean_m":float(w@lm[sigma][held,1,1])}},"layer_gate":bool(support and min(gam)>0 and pos(sc["nll"]["gains"]["L_minus_F"])),"practical_gate":bool(support and pos(sc["nll"]["gains"]["O_minus_F"]))}
        replay_ok=(not same) or replay<1e-6
        gate=bool(support and replay_ok and sets["30"]["layer_gate"] and sets["30"]["practical_gate"] and all(sets[str(int(s))]["gamma_positive_all_folds"] and sets[str(int(s))]["scores"]["nll"]["gains"]["L_minus_F"]["gain"]>0 for s in [15.,60.]))
        r["settings"][mode]={"status":"SCORED" if support and replay_ok else "SCORED_SUPPORT_OR_REPLAY_LIMITED","anchors":na,"endpoints":int(held.sum()),"individuals":ni,"coverage_anchors":ca,"coverage_endpoints":ce,"V14_observed_replay":{"same_support":same,"absolute_nll_error":replay},"observed_negative":float(w@(y[held]<0)),"scenarios":sets,"gate":gate,"folds":rows,"stops":dict(stops)}
    return r
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    r={"panel":"hypsignathus","status":"START","estimand":"stratum-specific PAVD tilt, hypothetical observation-error scenarios, actual destination conditional recorded elevation"}
    try:
        r["synthetic"]=selftest();s=next(x for x in json.loads((v1.SRC/"sources.json").read_text())["sources"] if x["id"]=="hypsignathus")
        sr={};d,st=v7.prep(s,sr);need(d is not None,"V7 "+st)
        old=json.loads((v1.HERE/"v14_hypsignathus_receipt.json").read_text());old7=json.loads((v1.HERE/"v7_hypsignathus_receipt.json").read_text());old10=json.loads((v1.HERE/"v10_hypsignathus_receipt.json").read_text())
        need(sr["raw_sha256"]==old["raw_sha256"]==old7["raw_sha256"]==old10["raw_sha256"] and sr["anchor_attrition"]==old7["anchor_attrition"] and len(d["ids"])==870 and len(set(d["ids"]))==19 and np.max(abs(np.asarray(sr["delta_terrain_sd_m"])-old7["delta_terrain_sd_m"]))<1e-8,"source replay")
        ss={};prep,st=v10.prep_cells(d,ss);need(prep is not None and prep["keep"].sum()==870,"V10 roster")
        r["raw_sha256"]=sr["raw_sha256"];xy,inv=np.unique(d["xy"][:,2:].reshape(-1,2),axis=0,return_inverse=True);rr={};r["gedi"]=rr;raw,pix=g13.fetch_profiles(xy,rr)
        need(rr["selected"]==old["gedi"]["selected"] and all(rr["files"][k]["sample_sha256"]==old["gedi"]["files"][k]["sample_sha256"] for k in rr["files"]),"V14 raster sample replay")
        feat,good,_=g13.profile(raw,10);q={};mask=v14.support(d,good,prep,pix,inv,q);need(q==old["support"],"V14 support replay")
        r.update(source_replay=True,support=q,latent_edges=LB.tolist(),observation_bins=[str(x) for x in OB],reference_mass=REF.tolist())
        r["validation"]=evaluate(d,feat[inv].reshape(len(d["ids"]),3,6),raw[inv,2:,0].reshape(len(d["ids"]),3,16),mask,old)
        r["primary_gate"]=all(r["validation"]["settings"].get(k,{}).get("gate",False) for k in ["individual","joint"]);r["status"]="LAYER_DENSITY_COMPLETE"
    except Exception as e:r.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__,reason=str(e)[:180] if isinstance(e,ValueError) and "://" not in str(e) else "source-stage stop")
    def scalar(x):
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x).__name__)
    payload=json.dumps(r,allow_nan=False,default=scalar);(a.out/"receipt.json").write_text(payload+"\n",encoding="utf8");print("GPS_3D_V15_RESULT "+payload,flush=True)
if __name__=="__main__":main()

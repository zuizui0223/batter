#!/usr/bin/env python3
"""V8 geometry-adjusted and within-animal matched temporal prediction."""
import argparse,json,math
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment
from pyproj import Transformer
import v7_temporal as v7
v1=v7.v1;v2=v7.v2;need=v7.need
PANELS=["eidolon","hypsignathus","phyllostomus_2023","myotis_vivesi","phyllostomus_2016","nyctalus_noctula"]
SCHEMES=[("primary",1.5,20.,False),("tight",1.25,10.,False),("broad",2.,40.,False),("same_anchor",1.5,20.,True)]
MODELS=v7.MODELS
def geometry(d):
    xy=d["xy"];n=len(xy)
    lon=np.repeat(xy[:,1,0],3);lat=np.repeat(xy[:,1,1],3)
    _,_,dis=v2.GEO.inv(lon,lat,xy[:,2:,0].ravel(),xy[:,2:,1].ravel())
    D=np.asarray(dis).reshape(n,3);need(np.isfinite(D).all() and (D>=0).all(),"distance")
    x,y=Transformer.from_crs(4326,6933,always_xy=True).transform(xy[:,1,0],xy[:,1,1])
    rc=np.floor(np.column_stack([x,y])/2000).astype(np.int64);sf=(rc[:,0]+2*rc[:,1])%3
    return D,np.log1p(D),sf
def match(d,L,sf,ratio,terrain,same):
    G=d["dG"];ids=d["ids"];pairs=[]
    if same:
        ok=(abs(L[:,0]-L[:,2])<=np.log(ratio)+1e-12)&(abs(G[:,0]-G[:,2])<=terrain+1e-12)
        ix=np.flatnonzero(ok);pairs=list(zip(ix,ix))
    else:
        groups=defaultdict(list)
        for i,k in enumerate(zip(ids,sf)):groups[k].append(i)
        for k,ix in groups.items():
            a=np.array(ix,int);n=len(a)
            dl=(L[a,0,None]-L[a,2][None,:])/np.log(ratio)
            dg=(G[a,0,None]-G[a,2][None,:])/terrain
            valid=(abs(dl)<=1+1e-12)&(abs(dg)<=1+1e-12)
            # Valid edges cost <=2; unmatched penalty > maximum possible total valid cost.
            dummy=2*n+1.
            cost=np.full((n,2*n),dummy);cost[:,:n]=np.where(valid,dl*dl+dg*dg,3*dummy)
            rr,cc=linear_sum_assignment(cost)
            for i,j in zip(rr,cc):
                if j<n:
                    need(valid[i,j],"invalid match")
                    pairs.append((a[i],a[j]))
    I=np.array(sorted(pairs),dtype=int).reshape(-1,2)
    if len(I):
        need(len(set(I[:,0]))==len(I) and len(set(I[:,1]))==len(I),"one-to-one match")
        need((ids[I[:,0]]==ids[I[:,1]]).all() and (sf[I[:,0]]==sf[I[:,1]]).all(),"matching group")
        need(np.max(abs(L[I[:,0],0]-L[I[:,1],2]))<=np.log(ratio)+1e-10 and np.max(abs(G[I[:,0],0]-G[I[:,1],2]))<=terrain+1e-10,"caliper")
    c=Counter(ids[I[:,0]]);keep=np.isin(ids[I[:,0]],[i for i,n in c.items() if n>=10])
    return I[keep],{"raw_matches":len(I),"raw_individuals":len(c),"eligible_matches":int(keep.sum()),"eligible_individuals":len(set(ids[I[keep,0]])),"raw_same_anchor":int((I[:,0]==I[:,1]).sum()),"ratio_caliper":ratio,"terrain_caliper_m":terrain,"same_anchor_only":same}
def balance(d,D,L,I):
    if not len(I):return {"matches":0,"geometry_balanced":False}
    a,b=I.T;w=v1.wt(d["ids"][a]);prior=d["Z"][:,1]-d["G"][:,1]
    vals={"log_distance":(L[a,0],L[b,2]),"distance_m":(D[a,0],D[b,2]),"delta_ground":(d["dG"][a,0],d["dG"][b,2]),"start_relative_recorded":(prior[a],prior[b]),"start_ground":(d["G"][a,1],d["G"][b,1]),"prior_speed":(d["B"][a,2],d["B"][b,2]),"solar_sin":(d["B"][a,0],d["B"][b,0]),"solar_cos":(d["B"][a,1],d["B"][b,1])}
    out={}
    for k,(x,y) in vals.items():
        m=np.array([w@x,w@y]);s=np.sqrt(np.array([w@((x-m[0])**2),w@((y-m[1])**2)]));pooled=np.sqrt(np.mean(s*s))
        smd=float((m[1]-m[0])/pooled) if pooled>1e-10 else 0. if abs(m[1]-m[0])<1e-10 else None
        ratio=float(s[1]/s[0]) if s[0]>1e-10 else 1. if s[1]<=1e-10 else None
        out[k]={"means":m.tolist(),"sd":s.tolist(),"smd_20_minus_5":smd,"sd_ratio_20_over_5":ratio,"paired_abs_mean":float(w@abs(y-x)),"paired_abs_q95":float(np.quantile(abs(y-x),.95)),"q05_50_95_5min":np.quantile(x,[.05,.5,.95]).tolist(),"q05_50_95_20min":np.quantile(y,[.05,.5,.95]).tolist()}
    passed=all(out[k]["smd_20_minus_5"] is not None and abs(out[k]["smd_20_minus_5"])<=.1 and out[k]["sd_ratio_20_over_5"] is not None and .8<=out[k]["sd_ratio_20_over_5"]<=1.25 for k in ["log_distance","delta_ground"])
    return {"matches":len(I),"individuals":len(set(d["ids"][a])),"same_anchor":int((a==b).sum()),"represented_anchors":len(set(I.ravel())),"original_anchor_fraction":len(set(I.ravel()))/len(d["ids"]),"geometry_balanced":bool(passed),"variables":out}
def model_inputs(d,L,adjust=True):
    P=d["Z"][:,1]-d["G"][:,1];Y=d["Z"][:,2:]-d["G"][:,1,None]
    X=[]
    for h in range(3):
        B=np.column_stack([d["B"],L[:,h],L[:,h]**2]) if adjust else d["B"]
        X.append([B,np.column_stack([B,P]),np.column_stack([B,d["dG"][:,h]]),np.column_stack([B,P,d["dG"][:,h]])])
    return X,Y
def score(W,hh,boot):
    P=W[:,:,2]-W[:,:,3];G=W[:,:,1]-W[:,:,3]
    def gain(x):
        return {"gain":float(x.mean()),"interval":np.quantile(x[boot].mean(1),[.025,.975]).tolist(),"positive":int((x>0).sum()),"individuals":len(x)}
    return {"loss":{str(v7.H[h]):dict(zip(MODELS,W[:,k].mean(0).tolist())) for k,h in enumerate(hh)},"P":{str(v7.H[h]):gain(P[:,k]) for k,h in enumerate(hh)},"G":{str(v7.H[h]):gain(G[:,k]) for k,h in enumerate(hh)},"P_short_minus_long":gain(P[:,0]-P[:,-1]),"G_long_minus_short":gain(G[:,-1]-G[:,0]),"relative_shift":gain((G[:,-1]-P[:,-1])-(G[:,0]-P[:,0])),"crossover_means":bool(P[:,0].mean()>G[:,0].mean() and G[:,-1].mean()>P[:,-1].mean())}
def validate(d,D,L,I,hh,ff,X,Y,cache,matched=False):
    ids=d["ids"][I[:,0]];out={}
    for mode,folds in ff.items():
        V=np.full((len(I),len(hh),4),np.nan);A=V.copy();VA=V.copy();AA=V.copy()
        held=np.zeros(len(I),bool);rows=[];stops=Counter()
        for f,(tr0,te0) in enumerate(folds):
            tr=tr0[I].all(1);te=te0[I].all(1)
            if tr.sum()<50 or te.sum()<10 or len(set(ids[tr]))<5:stops["support"]+=1;continue
            need(not set(ids[tr]).intersection(ids[te]) and not (held&te).any(),"held leakage")
            try:
                vv=np.zeros((te.sum(),len(hh),4));aa=vv.copy();va=vv.copy();ab=vv.copy()
                for k,h in enumerate(hh):
                    i=I[tr,k];j=I[te,k]
                    for m,x in enumerate(X[h]):
                        key=(mode,f,h,m)
                        if key not in cache:
                            cache[key]=v7.model(x[tr0],Y[tr0,h],d["ids"][tr0])
                        full=cache[key]
                        fit=v7.model(x[i],Y[i,h],d["ids"][i]) if matched else full
                        vv[:,k,m],aa[:,k,m]=v7.predict(fit,x[j],Y[j,h])
                        if matched:va[:,k,m],ab[:,k,m]=v7.predict(full,x[j],Y[j,h])
                need(np.isfinite(vv).all() and np.isfinite(aa).all(),"finite score")
            except ValueError as e:stops[str(e)[:120]]+=1;continue
            V[te]=vv;A[te]=aa
            if matched:VA[te]=va;AA[te]=ab
            held[te]=True;rows.append({"fold":f,"train":int(tr.sum()),"test":int(te.sum()),"train_individuals":len(set(ids[tr])),"test_individuals":len(set(ids[te]))})
        if not held.any():out[mode]={"status":"SUPPORT_STOP","coverage":0.,"stops":dict(stops),"folds":rows};continue
        u=sorted(set(ids[held]));groups=[held&(ids==i) for i in u]
        avg=lambda Z:np.array([Z[m].mean(0) for m in groups])
        rng=np.random.default_rng(20261203);boot=rng.integers(len(u),size=(1999,len(u)))
        nll=score(avg(V),hh,boot);mae=score(avg(A),hh,boot)
        cov=float(held.mean());support=cov==1 if mode=="individual" else cov>=.7 and len(u)>=5
        bal=balance(d,D,L,I[held][:,[0,-1]])
        def gate(a):return a["gain"]>0 and a["interval"][0]>0 and a["positive"]>=math.ceil(2*len(u)/3)
        passed=support and (bal["geometry_balanced"] if matched else True) and all(gate(x) for x in [nll["P"]["300"],nll["G"]["1200"],nll["P_short_minus_long"],nll["G_long_minus_short"]])
        out[mode]={"status":"SCORED" if support else "SCORED_SUPPORT_LIMITED","coverage":cov,"pairs":int(held.sum()),"individuals":len(u),"nll":nll,"mae":mae,"geometry":bal,"gate":bool(passed),"folds":rows,"stops":dict(stops)}
        if matched:out[mode]["full_training_same_test"]={"nll":score(avg(VA),hh,boot),"mae":score(avg(AA),hh,boot)}
    return out
def selftest():
    d={"ids":np.array(["a"]*10+["b"]*10),"dG":np.zeros((20,3)),"Z":np.zeros((20,5)),"G":np.zeros((20,5)),"B":np.zeros((20,4))}
    L=np.tile(np.array([1.,1.,1.]),(20,1));sf=np.zeros(20,int)
    I,s=match(d,L,sf,1.5,20.,False);need(len(I)==20 and (I[:,0]==I[:,1]).all(),"synthetic match")
    L[:10,2]=10;I,s=match(d,L,sf,1.5,20.,False);need(len(I)==10 and s["eligible_individuals"]==1,"synthetic caliper")
    return {"maximum_cardinality_toy":True,"caliper_toy":True}
def main():
    p=argparse.ArgumentParser();p.add_argument("--panel",choices=PANELS,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    s=next(x for x in json.loads((v1.SRC/"sources.json").read_text())["sources"] if x["id"]==a.panel)
    r={"panel":a.panel,"taxon":s["taxon"],"primary_terrestrial_HAE":s["datum"]=="ellipsoid" and not s.get("marine_control",False),"marine_control":bool(s.get("marine_control",False)),"status":"START"}
    try:
        r["synthetic"]=selftest();sr={};d,status=v7.prep(s,sr);need(d is not None,"V7 prep "+status)
        old=json.loads((v1.HERE/("v7_"+a.panel+"_receipt.json")).read_text())
        need(sr["raw_sha256"]==old["raw_sha256"] and sr["eligible_anchors"]==old["eligible_anchors"] and sr["eligible_individuals"]==old["eligible_individuals"] and sr["anchor_attrition"]==old["anchor_attrition"] and np.max(abs(np.asarray(sr["delta_terrain_sd_m"])-old["delta_terrain_sd_m"]))<1e-8,"V7 source replay")
        r.update(raw_sha256=sr["raw_sha256"],eligible_anchors=len(d["ids"]),eligible_individuals=len(set(d["ids"])),source_replay=True)
        D,L,sf=geometry(d);X,Y=model_inputs(d,L);ff=v7.folds(d);cache={}
        allI=np.repeat(np.arange(len(D))[:,None],3,axis=1)
        # All support counts and balance diagnostics precede new predictive scoring.
        matched={}
        r["matching_support"]={}
        for name,ratio,terrain,same in SCHEMES:
            I,support=match(d,L,sf,ratio,terrain,same);matched[name]=I
            r["matching_support"][name]={**support,"geometry":balance(d,D,L,I)}
        r["full_geometry"]=balance(d,D,L,allI[:,[0,2]])
        r["distance_adjusted"]=validate(d,D,L,allI,[0,1,2],ff,X,Y,cache)
        r["v7_fold_support_replay"]={k:([x["fold"] for x in z.get("folds",[])]==[x["fold"] for x in old.get("validation",{}).get(k,{}).get("folds",[])]) for k,z in r["distance_adjusted"].items()}
        r["matched_validation"]={}
        for name,I in matched.items():
            if len(I)<150 or len(set(d["ids"][I[:,0]]))<8:r["matched_validation"][name]={"status":"MATCH_SUPPORT_STOP"};continue
            v=validate(d,D,L,I,[0,2],ff,X,Y,cache,True)
            r["matched_validation"][name]={"status":"EVALUATED","validation":v}
        r["primary_gate"]=all(r["matched_validation"].get("primary",{}).get("validation",{}).get(k,{}).get("gate",False) for k in ["individual","joint"])
        r["status"]="GEOMETRY_DECOMPOSITION_COMPLETE"
    except Exception as e:r.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__,reason=str(e)[:200])
    def scalar(x):
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x).__name__)
    payload=json.dumps(r,allow_nan=False,default=scalar)
    (a.out/"receipt.json").write_text(payload+"\n",encoding="utf8")
    print("GPS_3D_V8_RESULT "+payload,flush=True)
if __name__=="__main__":main()

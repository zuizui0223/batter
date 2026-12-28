#!/usr/bin/env python3
"""Regional lineage inventory diagnostic; same range geometry and dated tree ensemble."""
import argparse,io,json,sys
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"phylogenetic_beta_geography"))
import phylogenetic_beta as pb
import functional_beta as fb
import taxonomic_beta as tb

SCHEMES=["global_area","regional_pool","regional_occupancy"]
def need(x,m):
    if not x:raise ValueError(m)
def make_groups(M,env):
    size=M.sum(1);n=len(size)
    rnames=sorted(env.region.unique())
    frac=np.stack([M[:,env.loc[env.region==r,"cell"].to_numpy()].mean(1) for r in rnames],axis=1)
    sig=((frac>0)*(1<<np.arange(len(rnames)))).sum(1)
    occ=np.divide(frac.sum(1),(frac>0).sum(1),out=np.zeros(n),where=(frac>0).sum(1)>0)
    def rank(v,k):
        q=pd.Series(v).rank(method="average",pct=True).to_numpy()
        return np.clip(np.ceil(q*k).astype(int)-1,0,k-1)
    a=rank(size,4)
    A=[np.flatnonzero(a==v) for v in np.unique(a)]
    B,bmeta=tb.strata(M,env);need(len(B)==28 and bmeta["movable_species"]==1137,"prior strata")
    C=[]
    for v in np.unique(sig):
        i=np.flatnonzero(sig==v);z=2*rank(size[i],2)+rank(occ[i],2)
        C.extend(i[z==k] for k in np.unique(z))
    out={"global_area":A,"regional_pool":B,"regional_occupancy":C}
    for key,g in out.items():
        need(np.array_equal(np.sort(np.concatenate(g)),np.arange(n)),"partition "+key)
        if key!="global_area":
            need(all(len(set(sig[i]))==1 for i in g),"region membership")
    meta={key:{"strata":len(g),"movable_species":sum(len(i) for i in g if len(i)>1),"min_size":min(map(len,g)),"max_size":max(map(len,g))} for key,g in out.items()}
    meta["regional_species_pool_sizes"]={r:int((frac[:,j]>0).sum()) for j,r in enumerate(rnames)}
    return out,meta,sig

def forms(d,obs):
    regions=sorted(d.region.unique())
    arr=[]
    for mask in [np.ones(len(d),bool)]+[(d.region==r).to_numpy() for r in regions]:
        dd=d.loc[mask].reset_index(drop=True)
        fit,A=pb.fit(dd,obs[mask])
        need(fit["status"]=="EVALUATED","WLS support")
        v=np.zeros(len(d));v[mask]=A[1]-A[0]
        need(abs(v@(obs[:,0]-obs[:,2])-fit["specificity"])<1e-10,"contrast form")
        arr.append(v)
    return ["pooled"]+regions,np.stack(arr)

def null_draws(D,A,W,groups,sig,forms,scheme):
    # The whole mapped tip identity is permuted, jointly across all trees.
    take=np.any(W[:,:3]>0,axis=1)
    A=A[:,take];v=W[take,0]-W[take,2]
    rng=np.random.default_rng(20261203)
    score=np.zeros((999,len(forms)))
    mu=np.zeros(D.shape[0])
    half1=np.zeros(D.shape[0]);half2=np.zeros(D.shape[0])
    for j in range(999):
        p=np.arange(D.shape[1])
        for ix in groups:
            if len(ix)>1:p[ix]=rng.permutation(ix)
        if j in (0,998):
            need(np.array_equal(np.sort(p),np.arange(len(p))),"valid permutation")
            for ix in groups:need(np.array_equal(np.sort(p[ix]),np.sort(ix)),"permutation stratum")
            if scheme!="global_area":need(np.array_equal(sig[p],sig),"exact regional inventory")
        B=D[:,p]@A;B.data=np.abs(B.data)
        y=.5*(B@v)
        need(np.isfinite(y).all() and y.min()>-1e-9,"null depth")
        score[j]=forms@y
        mu+=y/999
        if j<499:half1+=y/499
        else:half2+=y/500
    need(np.max(abs(mu-(499*half1+500*half2)/999))<1e-10,"MC halves")
    need(np.max(abs(forms@mu-score.mean(0)))<1e-10,"null linear replay")
    return {"prediction":mu,"half1":half1,"half2":half2,"scores":score}

def prediction_score(d,y,a,b,bootstrap=False):
    # fixed error comparison: A minus B, positive is improved by regional pool.
    q=d[["region","blockpair"]].copy();q["A"]=(y-a)**2;q["B"]=(y-b)**2
    g=q.groupby(["region","blockpair"])[["A","B"]].mean()
    g["gain"]=g.A-g.B;rr=g.groupby(level=0).mean()
    means=rr.mean()
    omit=[float(rr.drop(index=r).gain.mean()) for r in rr.index]
    out={"MSE_A":float(means.A),"MSE_B":float(means.B),"gain":float(means.gain),
         "relative_gain":float(means.gain/means.A),"positive_blocks":int((g.gain>0).sum()),
         "blockpairs":len(g),"regional_gain":rr.gain.to_dict(),
         "regional_MSE":rr[["A","B"]].to_dict(orient="index"),
         "omit_region_gain_range":[min(omit),max(omit)]}
    if bootstrap:
        rng=np.random.default_rng(20261203);draw=np.zeros(4999)
        for r in rr.index:
            v=g.loc[r,"gain"].to_numpy();draw+=v[rng.integers(len(v),size=(4999,len(v)))].mean(1)/len(rr)
        out["conditional_blockpair_bootstrap_95"]=np.quantile(draw,[.025,.975]).tolist()
    w=fb.wts(d);err=abs(w@((y-a)**2-(y-b)**2)-out["gain"])
    need(err<1e-12,"weighted gain replay");out["weight_replay_error"]=float(err)
    return out

def discrepancy(v,obs,centered=False):
    if centered:
        v=v-v.mean(1,keepdims=True);obs=obs-obs.mean()
    mu=v[:499].mean(0);sd=v[:499].std(0,ddof=1)
    need(np.all(sd>1e-12),"null SD")
    stat=float(np.max(abs((obs-mu)/sd)))
    test=np.max(abs((v[499:]-mu)/sd),axis=1)
    return {"statistic":stat,"p":float((1+(test>=stat).sum())/501),"calibration_mean":mu.tolist(),"calibration_sd":sd.tolist(),
            "test_null_interval":np.quantile(test,[.025,.975]).tolist()}
def main():
    p=argparse.ArgumentParser();p.add_argument("--phylacine",type=Path,required=True);p.add_argument("--trees",type=Path,required=True)
    p.add_argument("--v78",type=Path,required=True);p.add_argument("--prior",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    e,=fb.archived(a.v78,fb.ENVZIP,[("full_cell_climate.csv","b9fc2b6e64e0af884bb3e49a0c7e0c26111baaa0c59dddbde5e474b635189d95")])
    raw,nd=fb.archived(a.prior,"9d5c248a913c205118863bd2ca4fcf201a973fc965686a5df744124c44f44730",
          [("edges.csv","55fdb3645c5c3d0696fc6874ed870b9785cb1713f3a9cb0d38c84ba68f638f08"),("null_draws.csv","059972112a74d7df1d87fb931ec2286711dcda7fda060bf4a6d59de733311189")])
    prior=pd.read_csv(io.BytesIO(raw));oldnull=pd.read_csv(io.BytesIO(nd))
    env=pd.read_csv(io.BytesIO(e));need(len(env)==2487 and env.block.nunique()==232,"environment roster")
    env["cell"]=env.row*360+env.col;env,sc=fb.env_features(env)
    names,fam,M,audit=fb.ranges(a.phylacine);need(audit["range_count_sum"]==335117,"range total")
    flab,glab,_=tb.labels(names,fam,a.phylacine)
    d,D,ends,support,_=tb.edges(env,sc,M,flab,glab,"rook")
    need(len(d)==3984 and d.region.nunique()==4,"edge support")
    edge_error=pb.replay_edges(d,prior)
    trans,trees=pb.load_tree_source(a.trees);accum=defaultdict(lambda:np.zeros(5));treeaudit=[]
    for i in pb.INDICES:
        ww,_,rec=pb.branch_weights(trees[i],trans,names);rec["tree_index"]=i;treeaudit.append(rec)
        for k,v in ww.items():accum[k]+=v/len(pb.INDICES)
    A,W=pb.mat(accum,len(names));need(A.shape[1]==8616,"ensemble clades replay")
    Y=pb.calc(D,A,W);pb.check_y(Y,d)
    cols=pb.COLS+["older_tail_Myr","integrated_Myr"]
    err=float(np.max(abs(Y-prior[cols].to_numpy())));need(err<1e-8,"dated outcome replay")
    y=Y[:,0]-Y[:,2];need(y.min()>-1e-9,"observed depth")
    rn,F=forms(d,Y);observed=F@y
    groups,meta,sig=make_groups(M,env)
    sims={}
    for key in SCHEMES:
        sims[key]=null_draws(D,A,W,groups[key],sig,F,key)
        print("SCHEME_DONE "+key,flush=True)
    replay=float(np.max(abs(sims["regional_pool"]["scores"][:,0]-oldnull.specificity.to_numpy())))
    need(replay<1e-8,"prior pooled null replay")
    results={}
    for key,s in sims.items():
        v=s["scores"];obs=observed[1:]
        mean=v[:,1:].mean(0)
        results[key]={"expected_S":dict(zip(rn,v.mean(0).tolist())),
          "null_95":{r:np.quantile(v[:,i],[.025,.975]).tolist() for i,r in enumerate(rn)},
          "regional_residual_S":dict(zip(rn[1:],(obs-mean).tolist())),
          "regional_S_MSE":float(np.mean((obs-mean)**2)),
          "regional_sign_matches":int((np.sign(obs)==np.sign(mean)).sum()),
          "joint_regional_discrepancy":discrepancy(v[:,1:],obs),
          "centered_regional_discrepancy":discrepancy(v[:,1:],obs,True)}
    A0=sims["global_area"];B=sims["regional_pool"];C=sims["regional_occupancy"]
    pred={"B_vs_A":prediction_score(d,y,A0["prediction"],B["prediction"],True),
          "C_vs_A":prediction_score(d,y,A0["prediction"],C["prediction"],True),
          "B_vs_A_half1":prediction_score(d,y,A0["half1"],B["half1"]),
          "B_vs_A_half2":prediction_score(d,y,A0["half2"],B["half2"])}
    primary=pred["B_vs_A"];signs=all(v["gain"]>0 and all(x>0 for x in v["regional_gain"].values()) for v in pred.values())
    gate=bool(signs and primary["positive_blocks"]>=np.ceil(.8*primary["blockpairs"]) and primary["omit_region_gain_range"][0]>0)
    edge=d.copy();edge["Y_recent_minus_deep"]=y
    for key,s in sims.items():edge["pred_"+key]=s["prediction"]
    edge.to_csv(a.out/"edges.csv",index=False)
    out=[]
    for key,s in sims.items():
        o=pd.DataFrame(s["scores"],columns=rn);o.insert(0,"scheme",key);o.insert(1,"draw",np.arange(999));out.append(o)
    pd.concat(out,ignore_index=True).to_csv(a.out/"regional_null_draws.csv",index=False)
    result={"status":"COMPLETE","range_audit":audit,"tree_count":len(treeaudit),"ensemble_clades":A.shape[1],
            "edges":len(d),"zero_edges":int((d.species_T<1e-12).sum()),"support":support,"strata":meta,
            "prior_edge_replay":edge_error,"prior_dated_replay":err,"prior_null_replay":replay,
            "observed_S":dict(zip(rn,observed.tolist())),"observed_mean_Y":float(fb.wts(d)@y),
            "schemes":results,"prediction_comparison":pred,"primary_gate":gate}
    (a.out/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("LINEAGE_POOL_RESULT "+json.dumps(result,allow_nan=False,separators=(",",":")),flush=True)
if __name__=="__main__":main()

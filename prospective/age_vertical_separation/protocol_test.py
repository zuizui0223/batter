"""Count-scale test of young-pair excess; fixed design and stratified bootstrap."""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
from io import BytesIO
from hashlib import sha256
import json
import subprocess
import numpy as np
import pandas as pd
from scipy.special import expit
from threadpoolctl import threadpool_limits
from evolution import OUT, BASE

REPS=1999
BASE_SHA="09f83760f33b2ec4b83a3a40074a27c7942d7062"
PINS={"field_inventory.csv":("e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d","43bd15050d647082e334a8d8095cb8605c661039dd55d121ecc283abc5ea8971"),
      "node_ages.npz":("f94a6f2547711512d8191e69861d331936bfc12a","0081a5948191e33b3f9914f4dbe2934d1affa76861962bf3a4d459abc88830e1"),
      "horizontal.csv":("c0ea37cad74cfdd93ce25b1e738347f86698c9b5","cc2a56f02d842a6e5c4d4fd69058761c5c14d704891694eeea8a1935b91f88d7")}


def inputs(repo):
    raw={}
    for n,(blob,digest) in PINS.items():
        b=subprocess.check_output(["git","-C",str(repo),"show",f"{BASE_SHA}:{BASE}/{n}"])
        assert sha256(b).hexdigest()==digest
        assert __import__("hashlib").sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==blob
        raw[n]=BytesIO(b)
    return pd.read_csv(raw["field_inventory.csv"]),np.load(raw["node_ages.npz"]),pd.read_csv(raw["horizontal.csv"])


class Sample:
    def __init__(self,table,tree,method,cut):
        d=table[(table.method==method)&table.tree_match&(table.records>=cut)].reset_index(drop=True)
        self.d=d
        self.ij=np.array([p for _,g in d.groupby(["forest","condition"]) for p in combinations(g.index,2)]).T
        rep=[(s,list(combinations(u.index,2))) for s,u in d.groupby("species") if len(u)>=2]
        self.wij=np.array([p for _,pairs in rep for p in pairs]).T
        self.within_id=np.repeat(np.arange(len(rep)),[len(p) for _,p in rep])
        self.n=d.records.to_numpy(int)
        self.e=d.effort_ratio.to_numpy()
        self.tip=np.array([list(tree["names"]).index(sp) for sp in d.species])
        a,b=self.ij; self.ages=tree["ages_ma"][:,self.tip[a],self.tip[b]]
        self.fpair=d.forest.to_numpy()[a]
        self.genera=np.array(["/".join(sorted((x.split("_")[0],y.split("_")[0]))) for x,y in zip(d.species[a],d.species[b])])
        self.spp=np.array(sorted(set(d.species)))
        self.forests=[]
        for f,g in d.groupby("forest"):
            _,inv=np.unique(g.species,return_inverse=True)
            ap,bp=self.ij[:,self.fpair==f]
            mapper=dict(zip(g.index,inv))
            self.forests.append((f,g.index.to_numpy(),inv,inv.max()+1,np.flatnonzero(self.fpair==f),
                                 np.array([mapper[i] for i in ap]),np.array([mapper[i] for i in bp])))
        self.offset=np.zeros(len(d))
        for _,g in d.groupby(["forest","condition"]):
            p=(g.high.sum()+.5)/(g.low.sum()+.5)
            assert g.effort_ratio.nunique()==1
            self.offset[g.index]=np.log(p/g.effort_ratio.iloc[0])

    def response(self,counts):
        n=self.n[:,None];e=self.e[:,None];counts=counts.astype(float)
        x=np.log((counts+.5)/(n-counts+.5))-np.log(e)
        v=1/(counts+.5)+1/(n-counts+.5)
        def diff(ij):
            a,b=ij
            return (x[a]-x[b])**2-v[a]-v[b]
        return diff(self.ij),diff(self.wij),x

    def tau_weights(self,row_multiplicity):
        a,b=self.wij;w=row_multiplicity[a]*row_multiplicity[b]
        sums=np.bincount(self.within_id,weights=w)
        eligible=(sums>0).sum()
        if eligible==0:return None
        return np.divide(w,2*sums[self.within_id]*eligible,out=np.zeros(len(w)),where=sums[self.within_id]>0)

    def bootstrap(self,seed):
        rng=np.random.default_rng(seed);n=len(self.d);nf=len(self.forests)
        W=[];U=[]
        while len(W)<REPS:
            r=np.zeros(n);v=np.zeros(len(self.fpair))
            for order in rng.integers(nf,size=nf):
                _,ids,inv,ns,pi,a,b=self.forests[order]
                m=rng.multinomial(ns,np.full(ns,1/ns))
                r[ids]+=m[inv];v[pi]+=m[a]*m[b]
            tau=self.tau_weights(r)
            if tau is None:continue
            if np.any((self.ages<10)@v==0) or np.any((self.ages>=10)@v==0):continue
            W.append(v);U.append(tau)
        return np.stack(W),np.stack(U)


def point(S,Sw,ages,pair_weights,tau_weights):
    """20 fitted slopes and excesses for each response (columns)."""
    tau=np.maximum(0,tau_weights@Sw)
    old=(ages>=10)*pair_weights
    young=(ages<10)*pair_weights
    den=(old*ages**2).sum(1);ny=young.sum(1)
    if np.any(den==0) or np.any(ny==0):
        den=np.where(den==0,np.nan,den);ny=np.where(ny==0,np.nan,ny)
    beta=((old*ages)@S-2*(old*ages).sum(1)[:,None]*tau)/den[:,None]
    E=(young@S)/ny[:,None]-2*tau-beta*((young*ages).sum(1)/ny)[:,None]
    return tau,beta,E


def bootstrap_fit(S,Sw,ages,W,U,indices=None):
    tau=np.maximum(0,U@Sw)
    bounds=np.empty((len(ages),4,S.shape[1])) if indices is None else None
    passed=None if indices is None else np.zeros((len(ages),S.shape[1]),bool)
    for ti,t in enumerate(ages):
        ids=np.arange(S.shape[1]) if indices is None else np.flatnonzero(indices[ti])
        if not len(ids):continue
        old=t>=10;y=~old
        wo=W[:,old];wy=W[:,y];to=t[old];ty=t[y]
        den=wo@(to**2);oldsum=wo@to;ny=wy.sum(1);yt=(wy@ty)/ny
        for block in np.array_split(ids,max(1,(len(ids)+127)//128)):
            local=tau[:,block];Y=S[:,block]
            beta=((wo*to)@Y[old]-2*oldsum[:,None]*local)/den[:,None]
            E=(wy@Y[y])/ny[:,None]-2*local-beta*yt[:,None]
            if passed is None:
                q=np.vstack([np.quantile(beta,[.025,.975],axis=0),np.quantile(E,[.025,.975],axis=0)])
                bounds[ti][:,block]=q
            else:passed[ti,block]=np.quantile(E,.025,axis=0)>0
    return bounds if passed is None else passed


def simulations(g,tree,beta,tau,cut,paths):
    n=len(g.d);rng=np.random.default_rng(120410+cut)
    effects={"BM":np.empty((n,REPS)),"jump":np.empty((n,REPS))}
    for j,b in enumerate(beta):
        cols=np.arange(j,REPS,20);size=len(cols)
        edges=paths["edge"+str(j)].astype(float);length=paths["length"+str(j)]
        # Derive both effects from actual full-tree branch paths, then map to the rows.
        rate=max(0,float(b))/2
        normal=rng.normal(size=(len(length),size))
        BM=(edges*np.sqrt(rate*length))@normal
        jump=np.sqrt(rate*10)*edges@rng.normal(size=normal.shape)
        effects["BM"][:,cols]=BM[g.tip];effects["jump"][:,cols]=jump[g.tip]
    from scipy.stats import binom
    local=rng.normal(0,np.sqrt(tau),size=(n,REPS))
    eta=effects["BM"]+local+g.offset[:,None]+np.log(g.e[:,None])
    mask=rng.choice([-1.,1.],size=(len(tree["names"]),REPS))[g.tip]
    uniforms=rng.random((n,REPS))
    for key,k in [("BM",1),("K1.5",1.5),("K2",2),("K3",3),("jump",1)]:
        shift=effects["jump"] if key=="jump" else mask*np.log(k)
        prob=expit(eta+shift)
        yield key,g.response(binom.ppf(uniforms,g.n[:,None],prob))[:2]


def deletion_weights(g):
    unit=np.ones(len(g.d))
    base=g.tau_weights(unit)
    for f in np.unique(g.fpair):
        yield "forest",f,(g.fpair!=f).astype(float),g.tau_weights((g.d.forest.to_numpy()!=f).astype(float))
    for k in np.unique(g.genera):
        yield "genus_pair",k,(g.genera!=k).astype(float),base


def power(g,S,Sw,Enull,EK,W,U):
    _,_,e=point(S,Sw,g.ages,np.ones(S.shape[0]),g.tau_weights(np.ones(len(g.d))))
    candidate=(e>Enull[:,None])&(e>EK[:,None])
    stage1=((candidate.sum(0)>=16)&(np.median(e,axis=0)>np.median(Enull))&
            (np.median(e,axis=0)>np.median(EK))); ok=stage1.copy()
    # Every deletion must retain the sign. Stop work for failed replicates.
    for _,_,pw,tw in deletion_weights(g):
        ids=np.flatnonzero(ok)
        if not len(ids):break
        _,_,ex=point(S[:,ids],Sw[:,ids],g.ages,pw,tw)
        ok[ids]=np.median(ex,axis=0)>0
    ids=np.flatnonzero(ok)
    detected=np.zeros(S.shape[1],bool)
    if len(ids):
        pos=bootstrap_fit(S[:,ids],Sw[:,ids],g.ages,W,U,candidate[:,ids])
        detected[ids]=pos.sum(0)>=16
    return detected,stage1,int(ok.sum())


def run(d,tree,geo,method,cut,paths):
    g=Sample(d,tree,method,cut);S,Sw,_=g.response(g.d.high.to_numpy()[:,None])
    unit=np.ones(len(g.fpair));tw=g.tau_weights(np.ones(len(g.d)))
    tau,beta,_=point(S,Sw,g.ages,unit,tw)
    W,U=g.bootstrap(20261204+cut)
    ref={};raws=[]
    if method=="capture":
        for key,(sim,within) in simulations(g,tree,beta[:,0],float(tau[0]),cut,paths):
            if key=="jump":
                detected,eligible,after_drop=power(g,sim,within,ref["BM"],ref["K2"],W,U)
                pd.DataFrame({"rep":np.arange(REPS)+1,"generator_tree":np.arange(REPS)%20,"passed_thresholds_on_16_trees":eligible,"H2_detected":detected}).to_csv(OUT/f"jump_power_{cut}.csv.gz",index=False)
                break
            _,_,e=point(sim,within,g.ages,unit,tw)
            ref[key]=np.quantile(e,.975,axis=1)
            raws.append(e)
        np.savez_compressed(OUT/f"protocol_null_{cut}.npz",**dict(zip(ref,raws)))
        powerv=float(detected.mean())
    else:powerv=np.nan;after_drop=None
    tau,beta,e=point(S,Sw,g.ages,unit,tw)
    bounds=bootstrap_fit(S,Sw,g.ages,W,U)[:,:,0];e=e[:,0];beta=beta[:,0]
    tree_results=pd.DataFrame({"method":method,"cut":cut,"tree":tree["draw_indices"],"tau2":tau[0],"beta":beta,"E":e,
        **dict(zip(["beta_lo","beta_hi","E_lo","E_hi"],bounds.T)),**ref,"young_pairs":(g.ages<10).sum(1)})
    delete=[]
    for kind,name,pw,t in deletion_weights(g):
        _,_,ex=point(S,Sw,g.ages,pw,t)
        delete.append((kind,name,float(np.median(ex))))
    dl=pd.DataFrame(delete,columns=["omitted_type","omitted","median_E"]); dl["method"]=method;dl["cut"]=cut
    bs=np.median(bounds,axis=0)
    passed=0
    if method=="capture":
        passed=int(((bounds[:,2]>0)&(e>ref["BM"])&(e>ref["K2"])).sum())
        if powerv<.8:decision="insufficient_power"
        elif (passed>=16 and bs[2]>0 and np.median(e)>max(np.median(ref["BM"]),np.median(ref["K2"]))
              and (dl.median_E>0).all()):decision="H2"
        elif bs[0]>0 and bs[2]<=0:decision="H1"
        elif bs[0]<=0<=bs[1]:decision="H3"
        else:decision="inconclusive"
    else:decision="descriptive"
    summary=dict(method=method,cut=cut,forests=g.d.forest.nunique(),panels=g.d[["forest","condition"]].drop_duplicates().shape[0],
        species=g.d.species.nunique(),pair_instances=len(unit),repeat_species=len(set(g.within_id)),
        tau2=tau[0],beta=np.median(beta),beta_lo=bs[0],beta_hi=bs[1],E=np.median(e),E_lo=bs[2],E_hi=bs[3],
        power=powerv,pass_trees=passed,min_omission_E=dl.median_E.min(),decision=decision)
    if method=="capture":
        summary.update(power_count=int(detected.sum()),power_N=REPS,power_candidates=int(eligible.sum()),power_after_omission=after_drop,
            **{key+"_upper":float(np.median(val)) for key,val in ref.items()})
    a,b=g.ij;na=g.d.species.to_numpy()[a];nb=g.d.species.to_numpy()[b]
    genus_a=np.array([v.split("_")[0] for v in na]);genus_b=np.array([v.split("_")[0] for v in nb])
    sens=[]
    for key,mask in [("S3_congeneric",genus_a==genus_b),("S5_exclude_Artibeus_Dermanura",~(np.isin(genus_a,["artibeus","dermanura"])|np.isin(genus_b,["artibeus","dermanura"])))]:
        # Keep the all-pair old trend fixed for target-subset E; also report refit where possible.
        y=(g.ages<10)*mask;den=y.sum(1)
        EY=np.divide(y@S[:,0]-beta*(y*g.ages).sum(1),den,out=np.full(20,np.nan),where=den>0)-2*tau[0]
        _,bb,ee=point(S,Sw,g.ages,mask.astype(float),tw)
        for j in range(20):
            sens.append((method,cut,key,int(tree["draw_indices"][j]),int(den[j]),EY[j],bb[j,0],ee[j,0]))
    hmap={(v.a,v.b):(v.climate_D,v.range_Jaccard) for v in geo.itertuples()}
    hh=np.array([hmap.get(tuple(sorted(p)),(np.nan,np.nan)) for p in zip(na,nb)])
    panel=(g.d.forest+"@"+g.d.condition).to_numpy()[a]
    slopes=[]
    for j in range(20):
        for k,nm in enumerate(["climate_D","range_Jaccard"]):
            young=(g.ages[j]<10)&np.isfinite(hh[:,k])
            top=bot=0.;used=0
            for p in np.unique(panel[young]):
                sel=young&(panel==p);x=hh[sel,k];z=S[sel,0]
                if len(x)<2 or np.ptp(x)<1e-12:continue
                dw=x-x.mean();top+=dw@z;bot+=dw@dw;used+=len(x)
            slopes.append((method,cut,int(tree["draw_indices"][j]),nm,used,top/bot if bot>0 else np.nan))
    print(summary,flush=True)
    return summary,tree_results,dl,sens,slopes


if __name__=="__main__":
    parser=ArgumentParser();parser.add_argument("repo",type=Path);arg=parser.parse_args()
    d,t,h=inputs(arg.repo)
    paths=np.load(OUT/"tree_paths.npz")
    with threadpool_limits(limits=4):
        rows=[];trees=[];deletions=[];sens=[];s1=[]
        for m,c in [("capture",5),("capture",10),("acoustic",5)]:
            row,tr,dl,ss,sl=run(d,t,h,m,c,paths)
            rows.append(row);trees.append(tr);deletions.append(dl);sens+=ss;s1+=sl
            pd.DataFrame(rows).to_csv(OUT/"protocol_decision.csv",index=False)
            pd.concat(trees).to_csv(OUT/"protocol_tree_results.csv",index=False)
            pd.concat(deletions).to_csv(OUT/"protocol_deletions.csv",index=False)
            pd.DataFrame(sens,columns="method cut subset tree young_rows E_full_old_reference refit_beta refit_E".split()).to_csv(OUT/"protocol_subsets.csv",index=False)
            pd.DataFrame(s1,columns="method cut tree predictor pair_instances within_panel_slope".split()).to_csv(OUT/"young_geography.csv",index=False)

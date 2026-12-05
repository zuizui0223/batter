"""ACP1-S1: fixed-model binomial Laplace predictions; ERA5 sensitivity only."""
import argparse
import itertools as it
import json
import zlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import cholesky, cho_factor, cho_solve, solve_triangular
from scipy.special import expit, ndtri
from scipy.stats import binom, qmc
from threadpoolctl import threadpool_limits

HERE=Path(__file__).resolve().parent
VEG=HERE.parents[1]
BASE=HERE.parents[3]
PAPER=BASE.parent
ATL={"Paranapiacaba","RioDoce","SaltoMorato"}
KEY=["s1","s2","c1","c2","a","b"]
TRAITS=["logPF","logAR","logmass","plant","vertebrate"]
WEATHER=["T","RH","p","rain","wind"]
MODELS=["M0","M1","M2","M3"]

def inputs(path):
    raw=json.loads(path.read_text())
    assert raw["reference_validation"]["n"]==1178064
    assert raw["reference_validation"]["max_abs_db_m"]<1e-10
    a=pd.DataFrame(raw["rows"]).rename(columns={"site":"forest"})
    w=pd.DataFrame(raw["sites"]).rename(columns={"site":"forest"})
    assert len(a)==480 and len(w)==10 and w.support_fraction.ge(.9).all()
    assert a.groupby("species").peak_khz.nunique().eq(1).all()
    f=pd.read_csv(BASE/"field_inventory.csv").query("method=='capture' and tree_match and records>=5").copy()
    v=pd.read_csv(VEG/"sites.csv").query("containing_complete")[["forest","profile"]]
    c=pd.read_csv(BASE/"sdm_forest_inputs.csv")[["forest","canopy"]]
    t=pd.read_csv(VEG/"reported_traits.csv")[["species","aspect.ratio","peak.f"]]
    d=pd.read_csv(PAPER/"global_strategy_layers/observed_species_strategy.csv")
    f=f.merge(v,on="forest",validate="many_to_one").merge(c,on="forest",validate="many_to_one")
    f=f.merge(a[["forest","species","peak_khz","A70"]],on=["forest","species"],validate="many_to_one")
    f=f.merge(w[["forest",*WEATHER]],on="forest",validate="many_to_one").merge(t,on="species",validate="many_to_one")
    assert np.allclose(f["peak.f"],f.peak_khz)
    f=f.merge(d[["species","adult_mass_g","dphy_plant","dphy_vertebrate","dphy_invertebrate","foraging_stratum","split_source"]],on="species",how="left",validate="many_to_one")
    f=f[(f["aspect.ratio"]>0)&(f.adult_mass_g>0)].dropna(subset=["foraging_stratum","dphy_plant","dphy_vertebrate","dphy_invertebrate"])
    f=f.assign(logPF=np.log(f.peak_khz),logAR=np.log(f["aspect.ratio"]),logmass=np.log(f.adult_mass_g),plant=f.dphy_plant/100,vertebrate=f.dphy_vertebrate/100)
    f=f[f.groupby(["forest","condition"]).species.transform("size")>=2].sort_values(["forest","condition","species"]).reset_index(drop=True)
    assert len(f)==95 and f.species.nunique()==29 and f.forest.nunique()==10,(len(f),f.species.nunique(),f.forest.nunique())
    assert not f.duplicated(["forest","condition","species"]).any()
    assert ((f.high+f.low)==f.records).all() and f.effort_ratio.gt(0).all()
    with np.load(BASE/"node_ages.npz") as z:
        names=list(z["names"]); ages=z["ages_ma"]
    K=(1-ages/ages.max(axis=(1,2),keepdims=True)).mean(axis=0)
    f["tip"]=f.species.map(dict(zip(names,range(len(names)))))
    assert f.tip.notna().all()
    f["tip"]=f.tip.astype(int)
    return f,K

class Features:
    def __init__(self,train):
        self.guilds=sorted(train.foraging_stratum.unique())
        self.cols=TRAITS+["guild:"+s for s in self.guilds]
        raw=self.raw(train)
        self.stats={}
        for name in raw:
            if name in self.cols: subset=~train.duplicated("species").to_numpy()
            elif name in WEATHER or name=="profile": subset=~train.duplicated("forest").to_numpy()
            else: subset=np.ones(len(train),bool)
            val=raw[name][subset]; self.stats[name]=(val.mean(),val.std() or 1.)
        self.names={
            "M0":self.cols+WEATHER+[k+"*"+z for k in self.cols for z in ["canopy","profile"]],
            "M1":[],
            "M2":[],
            "M3":[]}
        self.names["M1"]=self.names["M0"]+["A70"]
        self.names["M2"]=self.names["M1"]+["A70*profile"]
        self.names["M3"]=self.names["M1"]+["T*profile","RH*profile","logPF*T","logPF*RH","logPF*T*profile","logPF*RH*profile"]
    def raw(self,f):
        r={k:f[k].to_numpy(float) for k in TRAITS+WEATHER+["canopy","profile","A70"]}
        for s in self.guilds:r["guild:"+s]=(f.foraging_stratum==s).to_numpy(float)
        for k in self.cols:
            for z in ["canopy","profile"]:r[k+"*"+z]=r[k]*r[z]
        for k in ["T","RH"]:
            r[k+"*profile"]=r[k]*r["profile"];r["logPF*"+k]=r["logPF"]*r[k];r["logPF*"+k+"*profile"]=r["logPF"]*r[k]*r["profile"]
        r["A70*profile"]=r["A70"]*r["profile"]
        return r
    def matrix(self,f,m):
        r=self.raw(f)
        return np.column_stack([(r[k]-self.stats[k][0])/self.stats[k][1] for k in self.names[m]])
    def profile(self,f):
        return (f.profile.to_numpy()-self.stats["profile"][0])/self.stats["profile"][1]
    def ident(self,tr):
        X=self.matrix(tr,"M2")[:,-1]
        out={}
        for m in ["M1","M3"]:
            Z=np.column_stack([np.ones(len(tr)), self.profile(tr),(tr.canopy.to_numpy()-25)/5,self.matrix(tr,m)])
            resid=X-Z@np.linalg.lstsq(Z,X,rcond=None)[0]
            out[m]={"rank":int(np.linalg.matrix_rank(Z)),"columns":Z.shape[1],"residual_sd_fraction":float(np.linalg.norm(resid)/np.linalg.norm(X))}
        return out

def kernel(a,b,K,F,m):
    q=K[np.ix_(a.tip.to_numpy(),b.tip.to_numpy())]
    same=a.forest.to_numpy()[:,None]==b.forest.to_numpy()[None,:]
    ss=same&(a.tip.to_numpy()[:,None]==b.tip.to_numpy()[None,:])
    za=(a.canopy.to_numpy()-25)/5; zb=(b.canopy.to_numpy()-25)/5
    ua,ub=F.profile(a),F.profile(b)
    return 9+1.5*q+same.astype(float)+.5*ss+.25*(1+q)*(np.outer(za,zb)+np.outer(ua,ub))+.25*F.matrix(a,m)@F.matrix(b,m).T

class Fit:
    def __init__(self,tr,K,F,m):
        self.tr,self.K,self.F,self.m=tr,K,F,m
        C=kernel(tr,tr,K,F,m)
        L=cholesky(C+np.eye(len(tr))*1e-8,lower=True)
        self.L=L
        n=tr.records.to_numpy(float); h=tr.high.to_numpy(float); off=np.log(tr.effort_ratio.to_numpy())
        def obj(z):
            f=L@z+off
            return .5*z@z+np.sum(n*np.logaddexp(0,f)-h*f)
        z=np.zeros(len(tr))
        for step in range(100):
            p=expit(L@z+off);g=z+L.T@(n*p-h)
            W=n*p*(1-p); H=np.eye(len(tr))+(L.T*W)@L
            if np.max(np.abs(g))<1e-7:break
            direction=cho_solve(cho_factor(H,lower=True),g)
            old=obj(z); scale=1.
            while obj(z-scale*direction)>old+1e-10 and scale>1e-8:scale*=.5
            z-=scale*direction
        p=expit(L@z+off);g=z+L.T@(n*p-h)
        assert np.max(np.abs(g))<1e-5,(m,step,np.max(np.abs(g)))
        self.z=z; self.H=cho_factor(np.eye(len(tr))+(L.T*(n*p*(1-p)))@L,lower=True)
        self.max_gradient=float(np.max(np.abs(g)))
    def predict(self,te):
        assert not set(te.forest)&set(self.tr.forest)
        Q=solve_triangular(self.L,kernel(te,self.tr,self.K,self.F,self.m).T,lower=True).T
        mu=Q@self.z
        cov=kernel(te,te,self.K,self.F,self.m)-Q@Q.T+Q@cho_solve(self.H,Q.T)
        cov=(cov+cov.T)/2
        assert np.linalg.eigvalsh(cov).min()>-1e-7
        return mu,cov
    def coef(self,name):
        i=self.F.names[self.m].index(name)
        q=solve_triangular(self.L,.25*self.F.matrix(self.tr,self.m)[:,i],lower=True)
        return float(q@self.z),float(np.sqrt(max(0,.25-q@q+q@cho_solve(self.H,q))))

def donor_orders(train):
    vals=[]
    for (s,c),g in train.groupby(["forest","condition"]):
        g=g.sort_values("species")
        q=g.high/(g.high+g.low*g.effort_ratio)
        for i,j in it.combinations(range(len(g)),2):vals.append((s,g.species.iat[i],g.species.iat[j],q.iat[j]-q.iat[i]))
    if not vals:return set()
    d=pd.DataFrame(vals,columns=["forest","a","b","q"]).groupby(["a","b","forest"]).q.mean().groupby(["a","b"]).mean()
    return set(d[abs(d)>1e-12].index)

class Target:
    def __init__(self,f,sites,power,seed,donors):
        a,b=sites
        raw=f[f.forest.isin(sites)].sort_values(["forest","condition","species"]).reset_index(drop=True)
        shared=set(raw[raw.forest==a].species)&set(raw[raw.forest==b].species)
        raw=raw[raw.species.isin(shared)].reset_index(drop=True);raw["row"]=np.arange(len(raw))
        unique=raw.drop_duplicates(["forest","species"]).reset_index(drop=True)
        self.query=unique.drop(columns=["high","low","records","effort_ratio","row"])
        lookup=pd.MultiIndex.from_frame(unique[["forest","species"]])
        self.lookup=lookup.get_indexer(pd.MultiIndex.from_frame(raw[["forest","species"]]))
        self.n=raw.records.to_numpy(int);self.e=raw.effort_ratio.to_numpy()
        keys=[];idx=[]
        for (c1,g1),(c2,g2) in it.product(raw[raw.forest==a].groupby("condition"),raw[raw.forest==b].groupby("condition")):
            g1=g1.set_index("species");g2=g2.set_index("species")
            for x,y in it.combinations(sorted(set(g1.index)&set(g2.index)),2):
                keys.append((a,b,c1,c2,x,y,(x,y) in donors))
                idx.append([g1.at[x,"row"],g1.at[y,"row"],g2.at[x,"row"],g2.at[y,"row"]])
        self.keys=pd.DataFrame(keys,columns=KEY+["donor"])
        self.idx=np.asarray(idx,int).reshape(-1,4).T
        if not len(keys):return
        self.obs=self.change(self.standardize(raw.high.to_numpy()))
        stream=(seed+zlib.crc32("|".join(sites).encode()))%2**32
        u=qmc.Sobol(d=len(unique)+len(raw),scramble=True,seed=stream).random_base2(power)
        self.normals=ndtri(np.clip(u[:,:len(unique)],1e-15,1-1e-15));self.uniform=u[:,len(unique):]
        N=len(u);self.coef=(2*np.arange(N)+1-N)/N**2
    def standardize(self,h):return h/(h+self.e*(self.n-h))
    def change(self,q):
        a,b,c,d=self.idx
        return np.abs(q[...,c]-q[...,d])-np.abs(q[...,a]-q[...,b])
    def score(self,fit):
        mu,cov=fit.predict(self.query)
        z=mu+self.normals@cholesky(cov+1e-9*np.eye(len(mu)),lower=True).T
        h=binom.ppf(self.uniform,self.n,expit(z[:,self.lookup]+np.log(self.e)))
        delta=self.change(self.standardize(h))
        loss=np.abs(delta-self.obs).mean(axis=0)-self.coef@np.sort(delta,axis=0)
        s=np.sign(np.where(abs(delta)<1e-12,0,delta));o=np.sign(np.where(abs(self.obs)<1e-12,0,self.obs))
        brier=sum(((s==k).mean(axis=0)-(o==k))**2 for k in [-1,0,1])
        return loss,brier

def score_panel(f,K,roster,power,seed):
    forests=sorted(f.forest.unique()); atl=sorted(set(forests)&ATL);other=sorted(set(forests)-ATL)
    splits=[("LO2",list(s),[s]) for s in it.combinations(forests,2)]
    splits.extend([("held_atlantic",atl,list(it.combinations(atl,2))),("held_other",other,list(it.combinations(other,2)))])
    rows=[];aud=[]
    for label,held,edges in splits:
        tr=f[~f.forest.isin(held)]
        if tr.forest.nunique()<3:continue
        donors=donor_orders(tr)
        targets=[Target(f,s,power,seed,donors) for s in edges]
        targets=[t for t in targets if len(t.keys)]
        if not targets:continue
        F=Features(tr);fits={m:Fit(tr,K,F,m) for m in MODELS}
        for target in targets:
            out=target.keys.assign(roster=roster,split=label)
            for m,fit in fits.items():
                out[m],out[m+"_brier"]=target.score(fit)
            rows.append(out)
        aud.append(dict(roster=roster,split=label,held=held,n_train=len(tr),train_forests=int(tr.forest.nunique()),ident=F.ident(tr),max_gradient=max(x.max_gradient for x in fits.values())))
    F=Features(f);fits={m:Fit(f,K,F,m) for m in MODELS}
    coef=fits["M2"].coef("A70*profile")
    full=dict(roster=roster,n=int(len(f)),species=int(f.species.nunique()),forests=int(f.forest.nunique()),coef_mean=coef[0],coef_sd=coef[1],ident=F.ident(f),max_gradient=max(x.max_gradient for x in fits.values()))
    return pd.concat(rows,ignore_index=True),aud,full

def summarize(d):
    rows=[];site_rows=[]
    for (roster,split),g in d.groupby(["roster","split"]):
        for endpoint in ["donor","all"]:
            h=g[g.donor] if endpoint=="donor" else g
            if h.empty:continue
            cols=MODELS+[m+"_brier" for m in MODELS]
            e=h.groupby(["s1","s2","a","b"])[cols].mean().groupby(["s1","s2"]).mean().reset_index()
            sites=pd.concat([e[["s1",*cols]].rename(columns={"s1":"forest"}),e[["s2",*cols]].rename(columns={"s2":"forest"})]).groupby("forest").mean()
            out=dict(roster=roster,split=split,endpoint=endpoint,forests=len(sites),edges=len(e),pairs=len(h[["a","b"]].drop_duplicates()),tables=len(h),**sites.mean().to_dict())
            for m in ["M0","M1","M3"]:
                out["gain_vs_"+m]=float((sites[m]-sites.M2).mean());out["improved_vs_"+m]=int((sites[m]>sites.M2+1e-12).sum())
            rows.append(out)
            site_rows.append(sites.reset_index().assign(roster=roster,split=split,endpoint=endpoint))
    return pd.DataFrame(rows),pd.concat(site_rows,ignore_index=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("weather",type=Path);p.add_argument("--out",type=Path,required=True);p.add_argument("--power",type=int,default=11);p.add_argument("--seed",type=int,default=104);p.add_argument("--primary-only",action="store_true")
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    f,K=inputs(args.weather)
    runs=[("five",f)]
    if not args.primary_only:
        runs.extend([("ten",f[f.records>=10]),("no_split",f[~f.split_source.astype(bool)])])
    data=[];aud=[];full=[]
    for name,g in runs:
        g=g[g.groupby(["forest","condition"]).species.transform("size")>=2].reset_index(drop=True)
        assert len(g)=={"five":95,"ten":64,"no_split":88}[name]
        r,a,c=score_panel(g,K,name,args.power,args.seed);data.append(r);aud.extend(a);full.append(c)
        print("completed",name,len(r),flush=True)
    d=pd.concat(data,ignore_index=True);summ,sites=summarize(d)
    d.to_csv(args.out/"scores.csv",index=False);summ.to_csv(args.out/"summary.csv",index=False);sites.to_csv(args.out/"forest_scores.csv",index=False)
    (args.out/"audit.json").write_text(json.dumps(dict(folds=aud,full=full,power=args.power,seed=args.seed),indent=2)+"\n")
    print(summ.to_string(index=False),flush=True);print(json.dumps(full),flush=True)
    g=summ.query("roster=='five' and split=='LO2' and endpoint=='donor'").iloc[0]
    gate=bool(g.gain_vs_M0>0 and g.gain_vs_M1>0 and g.improved_vs_M0>g.forests/2 and g.improved_vs_M1>g.forests/2)
    status=dict(predictive_screen=gate,primary_ERA5_Land="blocked",ecological_admission=False,why="Further block uncertainty, placebo and independent detection gate required even if screen passes")
    (args.out/"decision.json").write_text(json.dumps(status,indent=2)+"\n");print(status,flush=True)
if __name__=="__main__":
    with threadpool_limits(1):main()

"""Stronger observed-level references and count-conditioned simulation.
Reuses saved forecasts; no fits. See PROTOCOL.md.
"""
from pathlib import Path
import sys,hashlib,json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from threadpoolctl import threadpool_limits
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"vertical_fd_synthesis"))
from analysis import load_traits,read,METRICS
OUT=HERE/"results"
KEY=["holdout","forest","condition","metric"]
MODELS=["null","phylogeny","canopy"]
RHO=[0.,.05,.15]
N=4096
def seed(*parts):
    return np.random.default_rng(int.from_bytes(hashlib.sha256("|".join(map(str,(20261207,)+parts)).encode()).digest()[:8],"little"))
def sim_metric(ids,qs,D,plant):
    ans={}
    for k,d in D.items():
        good=np.isfinite(np.diag(d)[ids])
        if good.sum()<5:continue
        x=qs[:,good];ds=d[np.ix_(ids[good],ids[good])];n=x.shape[1];w=np.full(n,1/n)
        m=x.mean(1);ok=(m>1e-12)&(m<1-1e-12)
        Q=float(w@ds@w)
        v=(x-m[:,None])/n
        B=np.divide(-np.einsum("bi,ij,bj->b",v,ds,v),m*(1-m),out=np.full(len(m),np.nan),where=ok)
        assert np.nanmin(B,initial=0)>=-1e-7
        B=np.maximum(0,B)
        ans[k+"_B"]=B
        if Q>1e-12:ans[k+"_f"]=B/Q
        if k=="species":
            ans["species_TV"]=np.divide(.5*np.abs(v).sum(1),m*(1-m),out=np.full(len(m),np.nan),where=ok)
            ans["upper_mass"]=np.where(ok,m,np.nan)
    good=np.isfinite(plant[ids])
    if good.sum()>=5:
        p=plant[ids][good];x=qs[:,good];u=x.sum(1);l=(1-x).sum(1);ok=(u>1e-12)&(l>1e-12)
        ans["plant_diff"]=np.divide(x@p,u,out=np.full(len(u),np.nan),where=ok)-np.divide((1-x)@p,l,out=np.full(len(l),np.nan),where=ok)
    return ans
def main():
    OUT.mkdir(exist_ok=True)
    names,D,plant,_=load_traits();lookup={s:i for i,s in enumerate(names)}
    a=pd.read_csv("source-forecasts/held_rows.csv",keep_default_na=False).query("domain=='mapped13'").copy()
    key=["holdout","forest","condition","species"]
    assert not a.duplicated(key+["model"]).any()
    x=a[a.model=="null"][key+["high","records","effort_ratio"]].set_index(key).join(a.pivot(index=key,columns="model",values="p")).reset_index()
    assert x[MODELS].notna().all().all()
    ref=pd.read_csv("source-fd/held_panel_metrics.csv",keep_default_na=False)
    assert not ref.duplicated(KEY+["model"]).any()
    raw=ref.pivot(index=KEY,columns="model",values="pred").reset_index()
    raw=raw.merge(ref.query("model=='null'")[KEY+["obs"]],on=KEY,validate="one_to_one")
    all_obs=raw.query("holdout=='one_forest'").groupby(["forest","metric"]).obs.mean().reset_index()
    out=[];simrows=[];stop=[];maxerr=0
    for (h,f,c),g in x.groupby(key[:3]):
        ids=np.array([lookup[s] for s in g.species]);n=g.records.to_numpy(int);w=np.ones(len(g))
        obs=read(ids,w,g.high.to_numpy()/n,D,plant)
        assert len(set(ids))==len(ids) and g.effort_ratio.nunique()==1
        eligible=raw[(raw.holdout==h)&(raw.forest==f)&(raw.condition==c)]
        held=set(x[x.holdout==h].forest) if h=="five_together" else {f}
        for row in eligible.itertuples():
            k=row.metric
            maxerr=max(maxerr,abs(obs[k]-row.obs))
            for m in MODELS:
                direct=read(ids,w,g[m].to_numpy(),D,plant)[k]
                maxerr=max(maxerr,abs(direct-getattr(row,m)))
            train=all_obs[(~all_obs.forest.isin(held))&(all_obs.metric==k)].obs
            if len(train)<3:
                stop.append(dict(holdout=h,forest=f,condition=c,metric=k,train_forests=len(train),reason="training reference support"));continue
            rec=dict(holdout=h,forest=f,condition=c,metric=k,obs=row.obs,train_forests=len(train),train_mean=train.mean(),train_median=train.median())
            rec.update({"raw_"+m:getattr(row,m) for m in MODELS});out.append(rec)
        for m in MODELS:
            p=g[m].to_numpy(float)
            assert ((p>=0)&(p<=1)).all()
            for rho in RHO:
                rng=seed(h,f,c,m,rho)
                if rho==0:
                    P=np.broadcast_to(p,(N,len(p)))
                else:
                    p0=np.clip(p,1e-9,1-1e-9);t=1/rho-1
                    P=rng.beta(p0*t,(1-p0)*t,size=(N,len(p)))
                q=rng.binomial(n,P)/n
                ss=sim_metric(ids,q,D,plant)
                # Direct formula check on first 3 simulated draws against original read.
                for j in range(3):
                    dr=read(ids,w,q[j],D,plant)
                    for k,v in dr.items():
                        if k in ss and np.isfinite(v):assert abs(v-ss[k][j])<1e-7,(k,v,ss[k][j])
                for k in eligible.metric:
                    v=ss[k];valid=np.isfinite(v);fraction=valid.mean()
                    simrows.append(dict(holdout=h,forest=f,condition=c,metric=k,model=m,rho=rho,valid_fraction=fraction,
                                        mean=float(np.mean(v[valid])) if valid.any() else np.nan,median=float(np.median(v[valid])) if valid.any() else np.nan))
    assert maxerr<1e-7,maxerr
    base=pd.DataFrame(out);s=pd.DataFrame(simrows)
    base.to_csv(OUT/"raw_and_training.csv",index=False);s.to_csv(OUT/"simulation_panel.csv",index=False)
    pd.DataFrame(stop,columns=KEY+["train_forests","reason"]).to_csv(OUT/"training_support_stops.csv",index=False)
    coverage=s.groupby(KEY).valid_fraction.min().rename("min_valid_fraction").reset_index()
    common=base.merge(coverage,on=KEY,validate="one_to_one").query("min_valid_fraction>=.95")
    coverage.to_csv(OUT/"simulation_coverage.csv",index=False)
    long=base.melt(id_vars=KEY+["obs","train_forests"],value_vars=["train_mean","train_median"]+["raw_"+m for m in MODELS],var_name="model",value_name="pred")
    rows=[]
    def summarize(a,scope):
        a=a.copy();a["AE"]=abs(a.pred-a.obs);a["bias"]=a.pred-a.obs
        ff=a.groupby(["holdout","forest","metric","model"])[["obs","pred","AE","bias"]].mean().reset_index()
        for (h,k),g in ff.groupby(["holdout","metric"]):
            w=g.pivot(index="forest",columns="model",values="AE");assert w.notna().all().all()
            for m,v in g.groupby("model"):
                rho=float(spearmanr(v.obs,v.pred).statistic) if len(v)>=3 and np.ptp(v.pred)>1e-12 and np.ptp(v.obs)>1e-12 and not m.startswith("train_") else np.nan
                rows.append(dict(scope=scope,holdout=h,metric=k,model=m,forests=len(v),MAE=v.AE.mean(),bias=v.bias.mean(),rho=rho,wins_train_mean=int((w[m]<w.train_mean-1e-12).sum()),wins_train_median=int((w[m]<w.train_median-1e-12).sum())))
        return ff
    rf=summarize(long,"raw_all")
    pieces=[long.merge(common[KEY],on=KEY,validate="many_to_one")]
    ss=s.merge(common[KEY+["obs","train_forests"]],on=KEY,validate="many_to_one")
    for stat in ["mean","median"]:
        q=ss.copy();q["pred"]=q[stat];q["model"]="sim_"+q.model+"_"+q.rho.astype(str)+"_"+stat
        pieces.append(q[KEY+["obs","train_forests","model","pred"]])
    allsim=pd.concat(pieces,ignore_index=True);sf=summarize(allsim,"simulation_matched")
    result=pd.DataFrame(rows);result.to_csv(OUT/"summary.csv",index=False)
    rf.to_csv(OUT/"raw_forest.csv",index=False);sf.to_csv(OUT/"simulation_forest.csv",index=False)
    print("BASELINE_AUDIT",json.dumps({"raw_replay_max_error":maxerr,"simulation_draws":N,"eligible_reference_panels":len(base),"simulation_matched_panels":len(common),"reference_stops":len(stop),"simulation_stops":len(base)-len(common)}),flush=True)
    print("RAW RESULTS");print(result.query("scope=='raw_all' and metric in ['species_TV','phy_f','wing_f','call_f','diet_f','fineARPF_f','plant_diff','upper_mass']").to_string(index=False))
    print("SIM RESULTS");print(result.query("scope=='simulation_matched' and metric in ['species_TV','phy_f'] and not model.str.endswith('_median') or scope=='simulation_matched' and metric in ['species_TV','phy_f'] and model=='train_median'",engine="python").to_string(index=False))
    print("SIM TRAIT PRIMARY");print(result.query("scope=='simulation_matched' and metric in ['wing_f','call_f','diet_f','fineARPF_f'] and model in ['train_mean','train_median','raw_phylogeny','raw_canopy','sim_null_0.0_mean','sim_phylogeny_0.0_mean','sim_canopy_0.0_mean']").to_string(index=False))
if __name__=="__main__":
    with threadpool_limits(limits=1):main()

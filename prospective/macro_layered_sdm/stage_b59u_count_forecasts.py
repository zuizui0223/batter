"""B59U conditional observation distributions. No calibrated bat height or latent use."""
import argparse,json,math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.stats import binom,betabinom

def require(x,msg):
    if not bool(x):raise ValueError(msg)
def donor_weights(d):
    require(len(d)>0 and d.landscape.nunique()>=2,"At least two donor landscapes")
    w=1/(d.landscape.nunique()*d.groupby("landscape").panel.transform("size").to_numpy(float))
    require(abs(w.sum()-1)<1e-12,"donor weights")
    return w
def distributions(d,n,effort=1.,mode="raw"):
    """Return four count PMFs, analytical mean/variance and donor probability details."""
    require(isinstance(n,(int,np.integer)) and n>=1,"positive integer target count")
    require(np.isfinite(effort) and effort>0,"positive nominal effort")
    require(mode in ["raw","nominal"],"explicit mode")
    require((d.n>0).all() and (d.high>=0).all() and (d.high<=d.n).all(),"donor counts")
    w=donor_weights(d)
    p=(d.high.to_numpy(float)+.5)/(d.n.to_numpy(float)+1.)
    if mode=="nominal":
        e=d.effort_ratio.to_numpy(float);require(np.isfinite(e).all() and (e>0).all(),"nominal donor effort")
        odds=(p/(1-p))*effort/e;p=odds/(1+odds)
    k=d.n.to_numpy(float)+1.
    m=float(w@p);require(0<m<1 and (p>0).all() and (p<1).all(),"smoothed mean")
    x=np.arange(n+1)
    lm={
        "F":binom.logpmf(x,n,m),
        "M":logsumexp(np.log(w)[:,None]+binom.logpmf(x[None,:],n,p[:,None]),axis=0),
        "U":logsumexp(np.log(w)[:,None]+betabinom.logpmf(x[None,:],n,(m*k)[:,None],((1-m)*k)[:,None]),axis=0),
        "V":logsumexp(np.log(w)[:,None]+betabinom.logpmf(x[None,:],n,(p*k)[:,None],((1-p)*k)[:,None]),axis=0)}
    spread=float(w@((p-m)**2))
    variance={"F":m*(1-m)/n,"M":m*(1-m)/n+(1-1/n)*spread,
              "U":float(w@(m*(1-m)*(n+k)/(n*(k+1)))),
              "V":float(w@(p*(1-p)*(n+k)/(n*(k+1))+(p-m)**2))}
    models={}
    for name,v in lm.items():
        err=abs(float(logsumexp(v)));require(err<2e-8,"PMF normalization "+name)
        v=v-logsumexp(v);pmf=np.exp(v);cdf=np.cumsum(pmf);cdf[-1]=1.
        mean=float(pmf@(x/n));var=float(pmf@((x/n-mean)**2))
        require(abs(mean-m)<2e-8 and abs(var-variance[name])<2e-8,"mean/variance "+name)
        ints={}
        for level in [.50,.80,.95]:
            a=(1-level)/2;lo=int(np.searchsorted(cdf,a));hi=int(np.searchsorted(cdf,1-a))
            ints[str(int(level*100))]={"lower":lo,"upper":hi,"width_fraction":(hi-lo)/n,"model_mass":float(pmf[lo:hi+1].sum())}
        models[name]={"logpmf":v,"pmf":pmf,"cdf":cdf,"mean_fraction":mean,"variance_fraction":var,"intervals":ints,"normalization_error":err}
    return {"mean":m,"donor_spread":spread,"models":models,"weights":w,"donor_p":p}

def score(model,n,h):
    require(isinstance(h,(int,np.integer)) and 0<=h<=n,"observed upper count")
    c=model["cdf"][:-1];truth=np.arange(n)>=h
    out={"RPS":float(np.mean((c-truth)**2)),"log_score":float(-model["logpmf"][h]),
         "point_MSE":float((h/n-model["mean_fraction"])**2),"variance":model["variance_fraction"]}
    for level,v in model["intervals"].items():
        out["cover"+level]=float(v["lower"]<=h<=v["upper"])
        out["width"+level]=v["width_fraction"];out["mass"+level]=v["model_mass"]
        out["lo"+level]=v["lower"];out["hi"+level]=v["upper"]
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("catalogue",type=Path,help="Released empirical_capture_donors.csv")
    p.add_argument("--species",required=True);p.add_argument("--n",type=int,required=True)
    p.add_argument("--effort",type=float,default=1.);p.add_argument("--mode",choices=["raw","nominal"],required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args();require(a.n<=100000,"query count cap")
    d=pd.read_csv(a.catalogue);s="_".join(a.species.strip().casefold().replace("_"," ").split())
    d=d[d.species==s]
    require(d.landscape.nunique()>=2,"Exact nominal source label with recurrent landscape support required; no aliases or imputation")
    z=distributions(d,a.n,a.effort,a.mode);a.output.mkdir(exist_ok=True,parents=True)
    pd.DataFrame({"upper_count":np.arange(a.n+1),**{k:v["pmf"] for k,v in z["models"].items()}}).to_csv(a.output/"conditional_upper_count_distribution.csv",index=False)
    r={"species":s,"n":a.n,"nominal_effort_ratio":a.effort,"mode":a.mode,"donor_landscapes":int(d.landscape.nunique()),
       "donor_rows":len(d),"mean_fraction":z["mean"],"empirical_donor_spread":z["donor_spread"],"historical_label":bool(d.historical_label.any()),
       "models":{k:{j:v[j] for j in ["mean_fraction","variance_fraction","intervals"]} for k,v in z["models"].items()},
       "limits":"Conditional recorded capture count model. Assumes donor contexts transferable and a specified nominal effort ratio; not a probability of occupancy, feeding or flight height. Intervals are predictive scenarios for recorded upper counts."}
    (a.output/"conditional_upper_count_summary.json").write_text(json.dumps(r,indent=2,allow_nan=False))
    print(json.dumps(r,allow_nan=False))
if __name__=="__main__":main()

"""Independent deterministic check of the original eight and marginal shifts.

Effort correction, assignments and weights rebuilt from raw counts. No sample
redrawn or case reselected. Each species x panel has an independent Jeffreys (or uniform sensitivity)
posterior on the uncorrected upper probability. Within a case, history and
target use disjoint panels, and the two species have disjoint cells. This
factorizes P(history<0,target>0) and allows separate 1D convolutions.
The eight cases themselves share observations and are NOT independent.
"""
from collections import defaultdict
import csv
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np
from scipy.signal import fftconvolve
from scipy.special import betainc

def read(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f))

def source(home):
    mapping={}
    wing={}
    for r in read(home.parents[1]/"wing_distance/inputs/coverage.csv"):
        if r["v42"]:
            name=mapping[r["taxon_key"]]=r["canonical"]
            assert wing.setdefault(name,F(r["v42"]))==F(r["v42"])
    panels=defaultdict(dict)
    for r in read(home.parents[2]/"v42/data/pair_decisions_v09.csv"):
        if r["method"]!="capture" or r["absolute_effort_ratio_conflict"]!="0":
            continue
        if r["landscape_id"] in {"Catuaba","PedrasGrandes","Pinkaiti","Tolima"}:
            continue
        if not all(r[k]=="1" for k in ["paired_counts_known","binomial_archive_key","effort_ratio_consistent"]):
            continue
        name=mapping.get(r["taxon_key"])
        if not name:
            continue
        u,l,n,e=[F(r[k]) for k in ["upper_count","lower_count","count_total","effort_ratio"]]
        if n<5 or e<=0:
            continue
        assert u+l==n and u==int(u) and l==int(l)
        g=panels[r["landscape_id"],r["panel_id"]]
        assert name not in g
        g[name]=(int(u),int(l),float(e),int(r["archive_zero_unverified"]))
    assert sum(map(len,panels.values()))==174
    return wing,panels

def neg(x):
    return [(v,-w) for v,w in x]

@lru_cache(maxsize=120)
def cell(u,l,e,steps,prior):
    # Bin each *weighted* share at the nearest grid point by exact bin mass.
    x=(np.arange(steps)+.5)/steps
    raw=e*x/(1+(e-1)*x)
    return np.diff(betainc(prior+u,prior+l,raw),prepend=0.,append=1.)

def convolve(terms,N,prior):
    out=np.array([1.])
    zero=0
    for (u,l,e,flag),weight in terms:
        steps=int(N*abs(weight))
        assert N*abs(weight)==steps
        d=cell(u,l,e,steps,prior)
        if weight<0:
            d=d[::-1]
            zero+=steps
        out=fftconvolve(out,d)
    assert np.min(out)>-1e-12 and abs(out.sum()-1)<1e-10 and len(out)==2*N+1 and zero==N
    out=np.maximum(0,out)
    out/=out.sum()
    # Rounding d independent terms gives at most d/2 grid points of error.
    err=len(terms)//2
    p=out[N+1:].sum()+.5*out[N]
    lo=out[N+err+1:].sum()
    hi=out[N-err:].sum()
    quantiles=np.interp([.025,.5,.975],np.cumsum(out)-.5*out,(np.arange(len(out))-N)*(100/N))
    return p,lo,hi,quantiles,out

def absolute(d):
    N=len(d)//2
    return np.r_[d[N],d[:N][::-1]+d[N+1:]]

def expected(terms):
    return 100*sum(float(w)*u/(u+e*l) for (u,l,e,_),w in terms)

def run_case(r,wing,panels,N,prior=.5):
    h,l,t=r["high"],r["low"],r["target"]
    assert wing[h]>wing[l]
    sites=defaultdict(list)
    for (f,p),g in sorted(panels.items()):
        if h in g and l in g:
            assert g[h][2]==g[l][2]
            sites[f].append(g)
    donors=sorted(set(sites)-{t})
    assert int(r["n_donors"])==len(donors) and len(sites[t])==int(r["n_target_panels"])
    def terms(keys,name):
        return [(g[name],F(1,len(keys)*len(sites[f]))) for f in keys for g in sites[f]]
    H,L=terms([t],h),terms([t],l)
    A,B=terms(donors,h),terms(donors,l)
    history=B+neg(A)
    target=H+neg(L)
    high=H+neg(A)
    low=L+neg(B)
    for name,values in [("source_high",A),("source_low",B),("target_high",H),("target_low",L),
                        ("change_high",high),("change_low",low),("target_gap",target),("history_gap",neg(history))]:
        assert abs(float(r[name])-expected(values))<1e-8
    assert expected(history)>0 and expected(target)>0
    for k,values in [("target",H+L),("history",A+B)]:
        assert max(v[-1] for v,w in values)==int(r[k+"_flag"])
        assert min(v[0]+v[1] for v,w in values)==int(r[k+"_n_min"])
    a=convolve(history,N,prior)
    b=convolve(target,N,prior)
    out={k:r[k] for k in ["a","b","target","high","low"]}
    out.update(donors="|".join(donors),previous=float(r["p_joint_reverse"]),history_negative=a[0],
               target_positive=b[0],joint=a[0]*b[0],joint_grid_lo=a[1]*b[1],joint_grid_hi=a[2]*b[2])
    pm=[]
    for name,values in [("high",high),("low",low)]:
        p,_,_,q,d=convolve(values,N,prior)
        out[name+"_change"]=expected(values)
        out[name+"_up"]=p
        for k,v in zip(["lo","median","hi"],q):
            out[name+"_"+k]=v
        pm.append(absolute(d))
    # Unconditional marginal dominance, not conditioned on the reversal event.
    out["abs_high_larger"]=np.sum(pm[0]*(np.cumsum(pm[1])-.5*pm[1]))
    out["abs_low_larger"]=1-out["abs_high_larger"]
    return out

def main(home,prior=.5):
    wing,panels=source(home)
    rows=[r for r in read(home.parent/"results/precision.csv") if float(r["p_joint_reverse"])>=.95]
    assert len(rows)==8 and all(r["outcome"]=="reverse" for r in rows)
    for n in [3*2**13,3*2**15]:
        data=[run_case(r,wing,panels,n,prior) for r in rows]
        if n==3*2**13:
            coarse=data
        cell.cache_clear()
    for a,b in zip(coarse,data):
        b["grid_steps"]=n
        b["joint_grid_check"]=abs(b["joint"]-a["joint"])
        assert b["joint_grid_check"]<1e-5 and (prior!=.5 or abs(b["joint"]-b["previous"])<.006)
        assert b["joint_grid_hi"]-b["joint_grid_lo"]<.0002
        print(b["high"],b["low"],b["target"],*(round(b[k],8) for k in ["joint","joint_grid_lo","joint_grid_hi","high_up","low_up","abs_high_larger","joint_grid_check"]),flush=True)
    dest=home/"results"/("support.csv" if prior==.5 else "uniform.csv")
    dest.parent.mkdir(exist_ok=True)
    with dest.open("w",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows([{k:(f"{v:.10g}" if isinstance(v,float) else v) for k,v in r.items()} for r in data])

if __name__=="__main__":
    path=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parent
    main(path)
    main(path,1.)

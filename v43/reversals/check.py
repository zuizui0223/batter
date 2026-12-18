"""Independent reconstruction of the opposed rank forecasts from frozen counts.

Run from the current repository branch. The optional folder argument points
to v43/reversals. No import from any forecast or feature-fitting script.
"""
from collections import Counter, defaultdict
from csv import DictReader
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from statistics import mean
import sys


def read(p):
    with p.open(newline="", encoding="utf-8") as f:
        yield from DictReader(f)


def sign(v):
    return int(v > 0) - int(v < 0)


def close(x,y):
    assert abs(float(x)-float(y)) < 1e-8, (x,y)


def independently(here):
    wing_dir=here.parent/"wing_distance"
    wing={}
    mapping={}
    for r in read(wing_dir/"inputs/coverage.csv"):
        if r["v42"]:
            name=mapping[r["taxon_key"]]=r["canonical"]
            assert wing.setdefault(name,F(r["v42"]))==F(r["v42"])
    panels=defaultdict(dict)
    efforts={}
    for r in read(here.parents[1]/"v42/data/pair_decisions_v09.csv"):
        if r["method"]!="capture" or r["absolute_effort_ratio_conflict"]!="0":
            continue
        if r["landscape_id"] in {"Pinkaiti","Catuaba","Tolima","PedrasGrandes"}:
            continue
        if not all(r[k]=="1" for k in ("paired_counts_known","binomial_archive_key","effort_ratio_consistent")):
            continue
        name=mapping.get(r["taxon_key"])
        if not name:
            continue
        n,u,l,e=[F(r[k]) for k in ("count_total","upper_count","lower_count","effort_ratio")]
        if n<5 or e<=0:
            continue
        key=(r["landscape_id"],r["panel_id"])
        assert n==u+l and efforts.setdefault(key,e)==e and name not in panels[key]
        panels[key][name]=(100*u/(u+e*l),u,n)
    obs=defaultdict(lambda:defaultdict(list))
    for (site,panel),values in panels.items():
        for a,b in combinations(sorted(values),2):
            x,ua,na=values[a]
            y,ub,nb=values[b]
            rank=sign(ua*nb-ub*na)
            assert rank==sign(x-y)
            obs[a,b][site].append((rank,x-y))
    result={}
    for (a,b),sites in obs.items():
        if len(sites)<2:
            continue
        w=wing[a]-wing[b]
        gaps={f:mean(d for _,d in measures) for f,measures in sites.items()}
        for f,measures in sites.items():
            history=mean(v for s,v in gaps.items() if s!=f)
            if history*w>=0:
                continue
            signs=[s for s,d in measures]
            avg=mean(map(F,signs))
            signed=avg*sign(history)
            cls=("reverse" if signed<0 else "retain" if signed>0
                 else "cancel" if any(signs) else "tie")
            result[a,b,f]=dict(X=history/25,W=10*w,s=avg,q=(1+avg)/2,n_donors=len(sites)-1,
                               gap=gaps[f],panels=len(signs),score_history=50+50*signed,
                               score_wing=50-50*signed,outcome=cls,weight=F(1,len(sites)))
    source={(r["a"],r["b"],r["target"]):r for r in read(wing_dir/"results/forecasts.csv")
            if r["directions"]=="opposed"}
    assert source.keys()==result.keys() and len(result)==162
    for key,r in result.items():
        for k,v in r.items():
            if k not in ("outcome","weight"):
                close(source[key][k],v)
    return result


def weighted(rows):
    return sum(r["weight"]*r["score_wing"] for r in rows)/sum(r["weight"] for r in rows)


def summary(data):
    rows=list(data.values())
    counts=Counter(r["outcome"] for r in rows)
    assert [counts[s] for s in ("reverse","retain","tie","cancel")]==[75,79,8,0]
    assert sum(r["score_wing"]==100 for r in rows)==74
    bypair=defaultdict(list)
    bysite=defaultdict(list)
    byname=defaultdict(list)
    bydonors=defaultdict(list)
    for (a,b,f),r in data.items():
        bypair[a,b].append(r)
        bysite[f].append(r)
        for name in (a,b):
            byname[name].append(r)
        bydonors[r["n_donors"]].append(r)
    assert (len(bypair),len(byname),len(bysite))==(100,30,10)
    def score(group):
        return mean(mean(r["score_wing"] for r in t) for t in group.values())
    print("strict outcomes",counts)
    print("reversal score original weights, rows, equal opposed pairs, equal forests",
          *(round(float(x),7) for x in (weighted(rows),mean(r["score_wing"] for r in rows),
                                         score(bypair),score(bysite))))
    close(weighted(rows),48.7953207787)
    close(score(bypair),64.9)
    outcomes={p:{r["outcome"] for r in v} for p,v in bypair.items()}
    variable={p for p,v in outcomes.items() if {"reverse","retain"}<=v}
    assert len(variable)==8
    print("pairs by count",Counter(map(len,bypair.values())))
    print("pairs by outcome set",Counter(tuple(sorted(c)) for c in outcomes.values()))
    print("pairs showing both and their rows",len(variable),sum(len(bypair[p]) for p in variable))
    print("pairs including reversal",sum("reverse" in v for v in outcomes.values()))
    print("only one donor",Counter((len(v),v[0]["outcome"]) for v in bypair.values()
                                   if v[0]["n_donors"]==1))
    print("donors/target/species rows reverse retain tie reversal_score")
    for group in (bydonors,bysite,byname):
        for key,values in sorted(group.items(),key=lambda k:(-len(k[1]),k[0])):
            c=Counter(r["outcome"] for r in values)
            print(key,len(values),c["reverse"],c["retain"],c["tie"],round(float(weighted(values)),4))
    for label,keys in (("species",byname),("target",bysite)):
        out=[(float(weighted([v for (a,b,f),v in data.items() if
                  ((key!=f) if label=="target" else (key not in (a,b)))])),key) for key in keys]
        print("removing opposed rows for",label,min(out),max(out))
    for p in sorted(variable):
        print(p,[(f,r["outcome"],round(float(r["gap"]),2)) for (a,b,f),r in sorted(data.items())
                 if (a,b)==p])
    print("PASS all opposed forecasts and observed directions")


if __name__=="__main__":
    here=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parent
    summary(independently(here))

"""B7: taxonomic diet structure, paired-primer cohort; no prey trait or capture inference."""
import sys,json,itertools
from pathlib import Path
from collections import defaultdict
import pandas as pd
import numpy as np
HERE=Path(__file__).resolve().parent
import importlib.util
spec=importlib.util.spec_from_file_location("b6_source",HERE.parent/"prey_functional_access_b6/analyse.py")
b6=importlib.util.module_from_spec(spec)
spec.loader.exec_module(b6)
source,mean_dict=b6.source,b6.mean_dict
OUT=Path("prey-b7")
def profiles(raw,vals):
    order=raw.Order.fillna("").str.strip()
    family=raw.Family.fillna("").str.strip()
    valid=order.str.fullmatch("[A-Z][a-z]+")&family.str.fullmatch("[A-Z][a-z]+idae")
    allpos=vals.gt(0)
    coverage=(allpos.loc[valid].sum()/allpos.sum()).fillna(0)
    a=allpos.loc[valid].copy()
    a.index=order[valid]+"|"+family[valid]
    a=a.groupby(level=0).any()
    n=a.sum()
    ok=n.ge(2)&coverage.ge(.5)
    result={}
    for s in a.columns[ok]:
        taxa=a.index[a[s]]
        fam=dict.fromkeys(taxa,1/len(taxa));ord=defaultdict(float)
        for k,v in fam.items():ord[k.split("|")[0]]+=v
        result[s]={"family":fam,"order":dict(ord)}
    return result,coverage
def cells(prof,ids,meta):
    groups=defaultdict(list)
    for s in sorted(ids):
        r=meta.loc[s]
        if pd.isna(r.Site) or pd.isna(r.Region) or pd.isna(r.Species):continue
        groups[(str(r.Species),(str(r.Region),str(r.Site)))].append(prof[s])
    return {k:{**{x:mean_dict([r[x] for r in l]) for x in ["family","order"]},"n":len(l)} for k,l in groups.items() if len(l)>=3}
def dist(a,b,k):
    x,y=a[k],b[k]
    return sum(abs(x.get(t,0)-y.get(t,0)) for t in x.keys()|y.keys())/2
def rectangle_summary(rows):
    by=defaultdict(list)
    for r in rows:
        if all(r[k]["Q"] is not None for k in ["order","family"]):by[(r["a"],r["b"])].append(r)
    if not by:return {"n_pairs":0,"n_rectangles":0,"Q_order":None,"Q_family":None,"difference":None}
    q={k:float(np.mean([np.mean([r[k]["Q"] for r in v]) for v in by.values()])) for k in ["order","family"]}
    return {"n_pairs":len(by),"n_rectangles":sum(map(len,by.values())),"Q_order":q["order"],"Q_family":q["family"],"difference":q["order"]-q["family"]}
def rectangles(c):
    species=sorted({s for s,_ in c});sites=sorted({t for _,t in c})
    rows=[];within=[]
    for a,b in itertools.combinations(species,2):
        common=[s for s in sites if (a,s) in c and (b,s) in c]
        if common:within.append({"species":[a,b],"common_sites":len(common)})
        for x,y in itertools.combinations(common,2):
            ax,bx,ay,by=[c[k] for k in [(a,x),(b,x),(a,y),(b,y)]]
            r={"a":a,"b":b,"x":list(x),"y":list(y),"n":[u["n"] for u in [ax,bx,ay,by]]}
            for k in ["order","family"]:
                B=(dist(ax,bx,k)+dist(ay,by,k))/2;S=(dist(ax,ay,k)+dist(bx,by,k))/2
                r[k]={"B":B,"S":S,"Q":B/(B+S) if B+S>1e-12 else None}
            rows.append(r)
    good=[r for r in rows if all(r[k]["Q"] is not None for k in ["order","family"])]
    summ=rectangle_summary(good)
    ss=sorted({tuple(r[k]) for r in good for k in ["x","y"]})
    gg=sorted({r[k].split()[0] for r in good for k in ["a","b"]})
    gate=len(ss)>=4 and len(gg)>=3 and summ["n_pairs"]>=3 and len(good)>=6
    leave_site={":".join(s):rectangle_summary([r for r in good if list(s) not in (r["x"],r["y"])]) for s in ss}
    leave_genus={g:rectangle_summary([r for r in good if all(r[k].split()[0]!=g for k in ["a","b"])]) for g in gg}
    def passes(r):return r["n_pairs"]>=2 and r["Q_order"] is not None and r["Q_order"]>.5 and r["difference"]>0
    return {"summary":summ,"support_gate":gate,"direction_gate":gate and passes(summ) and all(passes(r) for r in [*leave_site.values(),*leave_genus.values()]),
        "rectangle_sites":len(ss),"rectangle_genera":gg,"within_site_pairs":within,
        "rows":rows,"leave_site":leave_site,"leave_genus":leave_genus}
def additive(c):
    keys=sorted(c);n=len(keys)
    if not n:return {"admitted":False,"n_cells":0}
    sp=sorted({s for s,_ in keys});si=sorted({t for _,t in keys})
    intercept=np.ones((n,1))
    species=np.array([[float(s==p) for p in sp] for s,t in keys])
    site=np.array([[float(t==p) for p in si] for s,t in keys])
    both=np.column_stack([site,species])
    rank=int(np.linalg.matrix_rank(both))
    connected=rank==len(sp)+len(si)-1
    out={"n_cells":n,"species":sp,"sites":len(si),"rank":rank,"residual_df":n-rank,"connected":connected,"admitted":connected and n-rank>=5}
    if not out["admitted"]:return out
    def sse(x,y):
        r=y-x@np.linalg.lstsq(x,y,rcond=None)[0]
        return float((r*r).sum())
    for k in ["order","family"]:
        taxa=sorted({t for v in c.values() for t in v[k]})
        y=np.array([[c[v][k].get(t,0.) for t in taxa] for v in keys])
        z={name:sse(x,y) for name,x in [("intercept",intercept),("site",site),("species",species),("both",both)]}
        out[k]={"sse":z,"species_beyond_site":(z["site"]-z["both"])/z["site"] if z["site"]>1e-12 else None,
            "site_beyond_species":(z["species"]-z["both"])/z["species"] if z["species"]>1e-12 else None}
    return out
def main():
    OUT.mkdir(exist_ok=True)
    meta,raw,both=source()
    prof={};cov={}
    for k,(t,v) in raw.items():prof[k],cov[k]=profiles(t,v)
    common=set(prof["epp"])&set(prof["zeale"])&both
    r={"base_both":len(both),"usable_both":len(common),"cohorts":{}}
    for label in ["both","each"]:
        r["cohorts"][label]={}
        for k in ["epp","zeale"]:
            ids=common if label=="both" else set(prof[k])
            c=cells(prof[k],ids,meta)
            a=additive(c)
            a["leave_site"]={":".join(s):additive({key:v for key,v in c.items() if key[1]!=s}) for s in sorted({t for _,t in c})}
            a["leave_genus"]={g:additive({key:v for key,v in c.items() if key[0].split()[0]!=g}) for g in sorted({s.split()[0] for s,_ in c})}
            r["cohorts"][label][k]={"base":len(both) if label=="both" else len(cov[k]),"usable":len(ids),
                "usable_species":meta.loc[sorted(ids)].Species.value_counts().to_dict(),
                "coverage_median":float(cov[k].loc[sorted(both if label=="both" else cov[k].index)].median()),
                "cells":len(c),"sites":len({t for _,t in c}),"species":len({s for s,_ in c}),"rectangles":rectangles(c),"additive":a}
    r["primary_direction_both"]=all(r["cohorts"]["both"][k]["rectangles"]["direction_gate"] for k in ["epp","zeale"])
    (OUT/"receipt.json").write_text(json.dumps(r,indent=2,allow_nan=False))
    for label,data in r["cohorts"].items():
        for k,v in data.items():
            z={**v,"rectangles":{x:y for x,y in v["rectangles"].items() if x not in ("rows","leave_site","leave_genus")},
                "additive":{x:y for x,y in v["additive"].items() if x not in ("leave_site","leave_genus")}}
            print("B7_RESULT "+label+" "+k+" "+json.dumps(z,allow_nan=False),flush=True)
if __name__=="__main__":
    main()

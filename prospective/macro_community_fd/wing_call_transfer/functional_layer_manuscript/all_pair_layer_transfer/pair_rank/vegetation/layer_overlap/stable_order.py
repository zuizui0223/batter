"""Compare the size of observed overlap shifts with the null at identical strict ranks."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import logsumexp

from overlap import CALL, EXTERNAL, OUT, equal_effort, training, write
sys.path.insert(0,str(OUT.parent/"paired_forests"))
from paired_change import MatchedTable
from structure_sdm import FOCAL

MEASURES = ["abs_change","expected","excess"]


def one_table(counts):
    a,b,c,d = counts
    tab = MatchedTable(counts)
    x2 = tab.x
    x1 = int(b.high+d.high)-x2
    h1,h2 = int(a.high+b.high),int(c.high+d.high)
    def gap(x,h,A,B):
        return equal_effort(x,B.records,B.effort_ratio)-equal_effort(h-x,A.records,A.effort_ratio)
    s1 = np.sign(x1*(int(a.records)+int(b.records))-int(b.records)*h1)
    s2 = np.sign(x2*(int(c.records)+int(d.records))-int(d.records)*h2)
    ix = tab.observation
    state = "tie" if s1[ix]*s2[ix]==0 else ("stable" if s1[ix]==s2[ix] else "reversed")
    delta = abs(abs(gap(x1,h1,a,b))-abs(gap(x2,h2,c,d)))
    keep = (s1==s1[ix]) & (s2==s2[ix])
    if state=="tie" or np.ptp(delta[keep])<1e-12:
        return state,False,keep.sum(),delta[ix],np.nan,np.nan
    w = np.exp(tab.log_coef[keep]-logsumexp(tab.log_coef[keep]))
    expected = w@delta[keep]
    return state,True,keep.sum(),delta[ix],expected,delta[ix]-expected


def summarize(g):
    if g.empty:
        return (0,0,0,0,0,np.nan,np.nan,np.nan)
    pairs = g.groupby(["s1","s2","a","b"])[MEASURES].mean().reset_index()
    edge = pairs.groupby(["s1","s2"])[MEASURES].mean().reset_index()
    site = pd.concat([edge.rename(columns={k:"forest"})[["forest",*MEASURES]] for k in ["s1","s2"]])
    sites = site.groupby("forest")[MEASURES].mean()
    return len(sites),len(edge),len(pairs[["a","b"]].drop_duplicates()),len(pairs),len(g),*sites.mean()


def main():
    raw = pd.read_csv(OUT/"predictions.csv.gz").query("model==@CALL and target=='change' and holdout=='individual'")
    field = training()[0].set_index(["forest","condition","species"])
    data = []
    for r in raw.itertuples():
        counts = [field.loc[(s,c,sp)] for s,c in [(r.s1,r.c1),(r.s2,r.c2)] for sp in [r.a,r.b]]
        assert counts[0].effort_ratio==counts[1].effort_ratio and counts[2].effort_ratio==counts[3].effort_ratio
        res = one_table(counts)
        assert abs(res[3]-abs(r.observed))<1e-10
        data.append((r.cutoff,r.s1,r.s2,r.c1,r.c2,r.a,r.b,*res))
    d = pd.DataFrame(data,columns="cutoff s1 s2 c1 c2 a b state informative configurations abs_change expected excess".split())
    write(d,"stable_tables.csv.gz")
    summaries,influence = [],[]
    for cutoff,panel in d.groupby("cutoff"):
        for region,rows in [("all",panel),("additional",panel[panel.s1.isin(EXTERNAL)&panel.s2.isin(EXTERNAL)])]:
            for state in ["stable","reversed","tie"]:
                subset = rows[rows.state==state]
                g = subset[subset.informative]
                for scope,sub in [("all",g)]+[(s,g[(g.a==FOCAL[0])&(g.b==s)]) for s in FOCAL[1:]]:
                    total = subset if scope=="all" else subset[(subset.a==FOCAL[0])&(subset.b==scope)]
                    summaries.append((cutoff,region,state,scope,len(total),*summarize(sub)))
                if state=="stable":
                    for name in sorted(set(g.s1)|set(g.s2)):
                        influence.append((cutoff,region,name,*summarize(g[(g.s1!=name)&(g.s2!=name)])))
    cols = "forests forest_pairs dyads pair_sites informative_tables obs_abs_change null_abs_change excess".split()
    write(pd.DataFrame(summaries,columns=["cutoff","region","state","scope","candidate_tables"]+cols),"stable_summary.csv")
    write(pd.DataFrame(influence,columns=["cutoff","region","omitted"]+cols),"stable_influence.csv")


if __name__=="__main__":
    main()

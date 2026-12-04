"""Independent arithmetic, output and bootstrap checks on the attachment test."""
from argparse import ArgumentParser
from pathlib import Path
from itertools import combinations
import json
import numpy as np
import pandas as pd
from numpy.testing import assert_allclose
from protocol_test import inputs,OUT


def main(repo):
    d,t,_=inputs(repo)
    data=d.query("records>=5 and tree_match")
    idx={n:i for i,n in enumerate(t["names"])}
    logs=np.log((data.high+.5)/(data.low+.5))-np.log(data.effort_ratio)
    var=1/(data.high+.5)+1/(data.low+.5)
    data=data.assign(log=logs,varx=var)
    panel_keys=["forest","method","condition"]
    assert [data.groupby(panel_keys).ngroups,data.forest.nunique(),data.species.nunique()]==[27,24,126]
    assert (data.groupby("species").size()>1).sum()==65
    pairs=[];gold=pd.read_csv(OUT/"protocol_tree_results.csv")
    tests=0
    for method,cut in [("capture",5),("capture",10),("acoustic",5)]:
        rows=data[(data.method==method)&(data.records>=cut)]
        tg=gold[(gold.method==method)&(gold.cut==cut)].sort_values("tree")
        tau=max(0,np.mean([g.log.var(ddof=1)-g.varx.mean() for _,g in rows.groupby("species") if len(g)>=2]))
        assert_allclose(tg.tau2,tau,atol=1e-12)
        stats=[]
        for (forest,condition),panel in rows.groupby(["forest","condition"]):
            for a,b in combinations(panel.itertuples(),2):
                ages=t["ages_ma"][:,idx[a.species],idx[b.species]]
                sa=(a.log-b.log)**2-a.varx-b.varx
                stats.append((ages,sa))
                if cut==5:pairs.append((tuple(sorted((a.species,b.species))),forest,np.median(ages)<10,method))
        tt=np.stack([x for x,y in stats],axis=1);ss=np.array([y for x,y in stats])
        for i,row in enumerate(tg.itertuples()):
            old=tt[i]>=10;young=~old
            b=np.linalg.lstsq(tt[i,old,None],ss[old]-2*tau,rcond=None)[0][0]
            e=(ss[young]-2*tau-b*tt[i,young]).mean()
            assert_allclose([row.beta,row.E],[b,e],atol=1e-10)
            tests+=1
        if method=="capture":
            null=np.load(OUT/f"protocol_null_{cut}.npz")
            for key in ["BM","K1.5","K2","K3"]:
                assert null[key].shape==(20,1999)
                assert_allclose(tg[key],np.percentile(null[key],97.5,axis=1),atol=1e-10)
            power=pd.read_csv(OUT/f"jump_power_{cut}.csv.gz")
            decision=pd.read_csv(OUT/"protocol_decision.csv").query("method=='capture' and cut==@cut").iloc[0]
            assert len(power)==1999 and sum(power.H2_detected)==decision.power_count
            assert decision.decision=="insufficient_power" and decision.power<.8
    young=[r for r in pairs if r[2]]
    assert len(pairs)==2792 and len({x[0] for x in pairs})==1824
    assert (len(young),len({x[0] for x in young}),len({x[1] for x in young}),sum(x[3]=="capture" for x in young))==(225,113,23,195)
    genera={tuple(sorted(n.split("_")[0] for n in x[0])) for x in young};assert len(genera)==46
    record=dict(panels=27,forests=24,taxa=126,all_pair_instances=len(pairs),all_unique_pairs=1824,
                median_tree_young_instances=len(young),young_unique_pairs=113,young_genus_combinations=46,
                young_forests=23,recurrent_species=65,independently_recomputed_trees=tests,
                boot_replicates=1999,BM_simulations=1999,alternative_simulations=1999)
    (OUT/"protocol_audit.json").write_text(json.dumps(record,indent=2))
    print(record)


if __name__=="__main__":
    p=ArgumentParser();p.add_argument("repo",type=Path);main(p.parse_args().repo)

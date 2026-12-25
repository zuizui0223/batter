"""Forest-level rank changes, intersection-union test, and finite-count sensitivities."""
import argparse
from itertools import combinations
from pathlib import Path
import sqlite3

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

HERE=Path(__file__).resolve().parent
FLAGS={("capture","PedrasGrandes"),("capture","Makiling"),("capture","BDFFP"),("acoustic","Amana")}


def write(df,path):
    df.to_csv(path,index=False,float_format="%.10g",lineterminator="\n")


def read(db):
    obs=pd.read_sql("""SELECT f.*,s.stratum,s.plant,s.vertebrate,s.invertebrate,m.taxon_id
      FROM forest_panel_v4 f JOIN map_strategy s USING(species) JOIN map_species m USING(species)
      ORDER BY method,forest,campaign,condition,species""",db)
    obs["n"]=obs.low+obs.high
    strat=["stratum","plant","vertebrate","invertebrate"]
    obs["strategy"]=obs[strat].astype(str).agg("|".join,axis=1)
    obs["flag"]=[(m,f) in FLAGS or (c=="Michuy2012" and h=="floodplain") for m,f,c,h in zip(obs.method,obs.forest,obs.campaign,obs.condition)]
    return obs


def comparisons(obs,cut,clean):
    d=obs[(obs.n>=cut)&(~obs.flag if clean else True)]
    keys=["method","forest","campaign","condition","strategy"]
    rec=[]
    for key,grp in d.groupby(keys):
        for aa,bb in combinations(grp.sort_values("species").itertuples(),2):
            rec.append((*key,aa.species,bb.species,aa.Index,bb.Index,int(aa.high),int(aa.low),int(bb.high),int(bb.low),
                        min(aa.n,bb.n),aa.effort_ratio))
    cols=keys+["a","b","row_a","row_b","ha","la","hb","lb","smaller_n","effort_ratio"]
    pairs=pd.DataFrame(rec,columns=cols)
    group=["method","a","b"]
    pairs=pairs.sort_values(["smaller_n","campaign","condition"],ascending=[False,True,True])
    pairs=pairs.drop_duplicates(group+["forest"])
    return pairs[pairs.groupby(group).forest.transform("size")>=3].sort_values(group+["forest"]).reset_index(drop=True)


def test(t):
    t=t.copy()
    ha,la,hb,lb=[t[c].to_numpy() for c in ("ha","la","hb","lb")]
    n=ha+la+hb+lb
    t["p_up"]=hypergeom.sf(ha-1,n,ha+hb,ha+la)
    t["p_down"]=hypergeom.cdf(ha,n,ha+hb,ha+la)
    t["delta_logodds"]=np.log((ha+.5)/(la+.5))-np.log((hb+.5)/(lb+.5))
    p_a=(ha+.5)/(ha+.5+(la+.5)*t.effort_ratio)
    p_b=(hb+.5)/(hb+.5+(lb+.5)*t.effort_ratio)
    t["delta_pct"]=100*(p_a-p_b)
    result=[]
    for (method,a,b),d in t.groupby(["method","a","b"]):
        u=d.loc[d.p_up.idxmin()]
        v=d.loc[d.p_down.idxmin()]
        p=min(1.,len(d)*max(u.p_up,v.p_down))
        result.append((method,a,b,len(d),d.delta_pct.min(),d.delta_pct.max(),u.forest,v.forest,u.p_up,v.p_down,p))
    s=pd.DataFrame(result,columns=["method","a","b","forests","min_pct","max_pct","a_higher_forest","b_higher_forest",
                                   "p_a_higher","p_b_higher","p_reversal"]).sort_values("p_reversal").reset_index(drop=True)
    s["p_holm"]=np.maximum.accumulate(np.minimum(1,s.p_reversal.to_numpy()*np.arange(len(s),0,-1)))
    assert (s.loc[s.p_holm<.05,"a_higher_forest"]!=s.loc[s.p_holm<.05,"b_higher_forest"]).all()
    return t,s


def sensitivity(obs,t,s,reps=500):
    # Reuse the same species-panel thinning for all its partners in each draw.
    rng=np.random.default_rng(721643)
    n=obs.n.to_numpy(int)
    h=obs.high.to_numpy(int)
    eff=np.minimum(30,n)
    potentials=np.tile(h[:,None],(1,reps))
    for idx in np.flatnonzero(n>30):
        potentials[idx]=rng.hypergeometric(h[idx],n[idx]-h[idx],30,size=reps)
    a,b=t.row_a.to_numpy(),t.row_b.to_numpy()
    ha,hb=potentials[a],potentials[b]
    at,bt=eff[a,None],eff[b,None]
    u=hypergeom.sf(ha-1,at+bt,ha+hb,at)
    v=hypergeom.cdf(ha,at+bt,ha+hb,at)
    order=[];pvals=[]
    for key,idx in t.groupby(["method","a","b"]).indices.items():
        order.append(key)
        pvals.append(np.minimum(1,len(idx)*np.maximum(u[idx].min(0),v[idx].min(0))))
    pvals=np.array(pvals)
    idx=np.argsort(pvals,axis=0)
    ranked=np.take_along_axis(pvals,idx,axis=0)
    adjusted=np.maximum.accumulate(np.minimum(1,ranked*np.arange(len(order),0,-1)[:,None]),axis=0)
    restore=np.take_along_axis(adjusted,np.argsort(idx,axis=0),axis=0)
    ret=pd.DataFrame(order,columns=["method","a","b"])
    ret["holm_fraction_cap30"]=(restore<.05).mean(1)
    ret["unadjusted_fraction_cap30"]=(pvals<.05).mean(1)
    return s.merge(ret,how="left",on=["method","a","b"],validate="1:1")


def run(db,out):
    out.mkdir(parents=True,exist_ok=True)
    obs=read(db)
    summary=[]
    for label,cut,clean in [("full5",5,False),("full10",10,False),("screen5",5,True),("screen10",10,True)]:
        local,s=test(comparisons(obs,cut,clean))
        if label=="full5":
            s=sensitivity(obs,local,s)
            write(local,out/"forest_rank_inputs.csv")
        write(s,out/f"rank_{label}.csv")
        for method,g in s.groupby("method"):
            r=(g.min_pct<0)&(g.max_pct>0)
            summary.append((label,method,len(g),r.sum(),((g.min_pct< -5)&(g.max_pct>5)).sum(),(g.p_reversal<.05).sum(),(g.p_holm<.05).sum()))
    write(pd.DataFrame(summary,columns=["sample","method","pairs","reversed","reversed_5pp","pair_p_lt05","holm_lt05"]),out/"rank_summary.csv")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("database",type=Path)
    p.add_argument("--out",type=Path,default=HERE/"results")
    args=p.parse_args()
    with sqlite3.connect(args.database) as db:run(db,args.out)

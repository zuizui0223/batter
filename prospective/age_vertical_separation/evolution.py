"""Geographic and lineage-restricted tests of the age gradient."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

OUT=Path(__file__).resolve().parent
BASE="prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer"
REGIONS = {
    "Europe": "Aargau Apennines Bavarian Belarus_E1 Thayatal",
    "North_America": "Greensboro Dzibilchaltun",
    "South_America": "Amana BDFFP Caparu Catuaba Guacharacal Madre_Selva Mocoa Nouragues Paracou Paranapiacaba Pinkaiti RioDoce Rio_Itaya SaltoMorato",
    "Asia": "Makiling Palanan",
}


def adjusted(upper, total, effort_ratio):
    return upper / (upper + effort_ratio * (total - upper))


def prepare(b):
    d=pd.read_csv(b/"field_inventory.csv").query("tree_match and records>=5 and forest!='PedrasGrandes'").copy()
    d["region"]=d.forest.map({f:r for r,fs in REGIONS.items() for f in fs.split()})
    assert d.region.notna().all()
    geo=pd.read_csv(b/"horizontal.csv")
    eligible=set(geo.query("climate_D>=.8 and range_Jaccard>0")[["a","b"]].itertuples(index=False,name=None))
    tree=np.load(b/"node_ages.npz")
    names=tree["names"]; ix={n:i for i,n in enumerate(names)}; ages=tree["ages_ma"]
    records=[]
    for (method,f,c),g in d.groupby(["method","forest","condition"]):
        assert g.effort_ratio.nunique()==1
        e=g.effort_ratio.iloc[0]
        for a,beta in combinations(g.sort_values("species").itertuples(),2):
            if (a.species,beta.species) not in eligible:continue
            i,j=ix[a.species],ix[beta.species]
            n,m,k,l=map(int,[a.records,beta.records,a.high,beta.high])
            h=k+l
            grid=np.arange(max(0,h-n),min(m,h)+1)
            null=hypergeom.pmf(grid,n+m,m,h)@np.abs(adjusted(grid,m,e)-adjusted(h-grid,n,e))
            raw=abs(adjusted(k,n,e)-adjusted(l,m,e))
            records.append((method,f,c,a.species,beta.species,i,j,min(n,m),0<h<n+m,raw,raw-null))
    pairs=pd.DataFrame(records,columns="method forest condition a b i j minimum informative raw corrected".split())
    pairs["congeneric"]=[a.split("_")[0]==b.split("_")[0] for a,b in zip(pairs.a,pairs.b)]
    pairs["median_age"]=np.median(ages,axis=0)[pairs.i,pairs.j]
    # Reconcile the earlier informative-only field table before analysing the extensions.
    keys=["method","forest","condition","a","b"]
    old=pd.read_csv(OUT/"reference_age_pairs.csv.gz").set_index(keys).sort_index()
    actual=pairs[pairs.informative].set_index(keys).sort_index()
    assert old.index.equals(actual.index)
    np.testing.assert_allclose(actual.corrected,old.corrected,atol=1e-12)
    labels={n:tuple(sorted(g.region.unique())) for n,g in d.groupby("species")}
    return pairs,ages,names,labels,tree["draw_indices"]


def permutations(names,labels,lineage):
    blocks=defaultdict(list)
    for i,n in enumerate(names):
        if n in labels:
            blocks[(labels[n],n.split("_")[0] if lineage else "")].append(i)
    mobile=set(i for g in blocks.values() if len(g)>1 for i in g)
    ids=np.tile(np.arange(len(names)),(2000,1))
    rng=np.random.default_rng(4122026)
    for row in ids[1:]:
        for group in blocks.values():
            if len(group)>1:row[group]=rng.permutation(group)
    return ids,mobile


def layout(df):
    grouped={}
    for (f,c),g in df.groupby(["forest","condition"]):
        if len(g)>=3 and g.median_age.nunique()>=2:
            grouped.setdefault(f,[]).append(g)
    return grouped


def moments(groups,matrix,assign):
    by_forest=[];mobiles=set();targets=set()
    for panels in groups.values():
        terms=[]
        for g in panels:
            i,j=g.i.to_numpy(),g.j.to_numpy()
            x=matrix[assign[:,i],assign[:,j]]
            for pair,v in zip(zip(i,j),np.ptp(x,axis=0)):
                targets.add(pair)
                if v>1e-10:mobiles.add(pair)
            x=x-x.mean(axis=1)[:,None]
            yc=g.corrected.to_numpy()-g.corrected.mean()
            terms.append(np.stack([x@yc/len(g),np.mean(x*x,axis=1)]))
        by_forest.append(np.mean(terms,axis=0))
    return np.array(by_forest),len(mobiles),len(targets)


def analyze(pairs,ages,names,labels,draws):
    perms={k:permutations(names,labels,k=="genus_region") for k in ["genus_region","region"]}
    t=ages.copy(); t[:,np.arange(len(names)),np.arange(len(names))]=1.
    assert (t>0).all()
    logt=np.log2(t); mean_log=logt.mean(0); identity=np.arange(len(names))[None,:]
    results=[];held=[];treeout=[];nullout=[];omitted=[]
    for cutoff in (5,10):
        for method,raw in pairs[pairs.minimum>=cutoff].groupby("method"):
            for spec,part in [("all",raw),("informative",raw[raw.informative]),
                              ("congeneric",raw[raw.congeneric]),("young_10Ma",raw[raw.median_age<=10])]:
                groups=layout(part)
                if len(groups)<2:
                    omitted.append((cutoff,method,spec,len(groups)));continue
                fm,_,n=moments(groups,mean_log,identity)
                f=fm[:,:,0]
                if np.any(f[:,1]<=0):raise ValueError("No observed age variation")
                top,den=f.mean(0);s=top/den
                other=f.sum(0)[None,:]-f
                beta=other[:,0]/other[:,1]
                gain=2*beta*f[:,0]-beta**2*f[:,1]
                for forest,lr,g,own in zip(groups,beta,gain,f):
                    held.append((cutoff,method,spec,forest,lr,own[0]/own[1],g))
                ss=[]
                for idx,lt in zip(draws,logt):
                    z,_,_=moments(groups,lt,identity);m=z.mean(0)[:,0]
                    ss.append(m[0]/m[1]);treeout.append((cutoff,method,spec,int(idx),ss[-1]))
                results.append(dict(cutoff=cutoff,method=method,subset=spec,forests=len(groups),pairs=n,
                    slope=s,positive_forests=int((f[:,0]>0).sum()),tree_min=min(ss),tree_max=max(ss),
                    jack_min=min(beta),jack_max=max(beta),mean_cv_gain=gain.mean(),positive_cv_forests=int((gain>0).sum())))
                if spec!="all":continue
                for key,(p,mobile) in perms.items():
                    fm,change,total=moments(groups,mean_log,p)
                    m=fm.mean(0)
                    z=np.divide(m[0],m[1],out=np.full_like(m[0],np.nan),where=m[1]>1e-12)
                    assert np.isfinite(z).all() and np.isclose(z[0],s)
                    assert np.ptp(z[1:])>1e-9
                    nullout.append(dict(cutoff=cutoff,method=method,null=key,slope=s,
                        null_mean=z[1:].mean(),null025=np.quantile(z[1:],.025),null975=np.quantile(z[1:],.975),
                        p=(1+(z[1:]>=s-1e-12).sum())/len(z),mobile_roster=len(mobile),
                        changeable_pairs=change,target_pairs=total))
    data=pd.DataFrame(nullout)
    for _,g in data.groupby(["cutoff","null"]):
        assert len(g)==2
        order=g.sort_values("p").index
        data.loc[order,"holm_p"]=np.minimum(1,np.maximum.accumulate(data.loc[order,"p"].to_numpy()*[2,1]))
    data.to_csv(OUT/"age_nulls.csv",index=False)
    pd.DataFrame(results).to_csv(OUT/"age_tests.csv",index=False)
    pd.DataFrame(held,columns="cutoff method subset forest other_forest_slope local_slope gain_in_centered_MSE".split()).to_csv(OUT/"age_forest_forecasts.csv",index=False)
    pd.DataFrame(treeout,columns="cutoff method subset tree slope".split()).to_csv(OUT/"age_tree_draws.csv",index=False)
    pd.DataFrame(omitted,columns="cutoff method subset eligible_forests".split()).to_csv(OUT/"age_support_stops.csv",index=False)
    print(data.round(5).to_string(index=False))
    print(pd.DataFrame(results).query("cutoff==5").round(5).to_string(index=False))


if __name__=="__main__":
    p=ArgumentParser();p.add_argument("repo",type=Path);args=p.parse_args()
    analyze(*prepare(args.repo/BASE))

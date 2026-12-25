"""Held-forest comparisons of a horizontal null, measured layers and phylogenetic/trait priors."""
from itertools import combinations, permutations
from math import factorial
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import rankdata

HERE=Path(__file__).resolve().parent
BASE=HERE.parent/"resource_climate_layers"
sys.path.insert(0,str(BASE))
import layers

REGIONS={"BDFFP":"South_America","RioDoce":"South_America","Amana":"South_America","Catuaba":"South_America",
         "Makiling":"East_Asia","Palanan":"East_Asia","Aargau":"Europe","Thayatal":"Europe","Bavarian":"Europe","Belarus_E1":"Europe"}


def measures(y,p):
    y,p=np.asarray(y),np.asarray(p)
    i,j=np.triu_indices(len(p),1)
    obs=y[i]-y[j];pred=p[i]-p[j]
    # Ties from the measured response carry no direction. A tied forecast receives half credit.
    keep=abs(obs)>1e-10
    sign=np.sign(np.where(abs(pred)<1e-10,0,pred))*np.sign(obs)
    return dict(gap_mae=np.mean(abs(obs-pred)),separation_mae=np.mean(abs(abs(obs)-abs(pred))),
                concordance=np.mean((1+sign[keep])/2) if keep.any() else np.nan,
                comparable_pairs=int(keep.sum()),q_mae=np.mean(abs(y-p)))


def shuffle_p(y,p,seed):
    y,p=np.asarray(y),np.asarray(p)
    if np.ptp(p)<1e-10 or np.ptp(y)<1e-10:
        return 1.
    # Reassign species labels once per species, never independently per pair.
    x=rankdata(p);x-=x.mean()
    v=rankdata(y);v-=v.mean()
    obs=x@v
    n=len(x)
    if factorial(n)<=40320:
        return sum(x[list(o)]@v>=obs-1e-9 for o in permutations(range(n)))/factorial(n)
    rng=np.random.default_rng(seed)
    return (1+sum(rng.permutation(x)@v>=obs-1e-9 for j in range(9999)))/10000


def main():
    field,t,cov=layers.inputs()
    external=pd.read_csv(HERE/"external.csv").query("exact and low+high>0")
    ext=layers.climate_deviation(external.merge(t,on="species",how="left",validate="many_to_one"))
    all_targets=pd.concat([field.assign(source="legacy"),ext.assign(source="external")],ignore_index=True)
    p_rows=[];score=[];g_scores=[];sisters=[]
    atlas=pd.read_csv(HERE.parent/"sister_species_layers/sisters.csv")
    pred=pd.read_csv(HERE.parent/"outputs/global_trait_structure/forest_guild_predictions_family.csv")
    pred=pred.query("penalty==1 and model in ['B','wing']")
    for (source,forest,method),target in all_targets.groupby(["source","forest","method"]):
        # Both external capture datasets are evaluated against the fixed original roster.
        # All methods from a held landscape are excluded before fitting.
        others=field[(field.forest!=forest)&(field.method==method)]
        for cutoff in [5,10]:
            held=target[target.low+target.high>=cutoff].copy()
            donor=others[others.low+others.high>=cutoff].copy()
            for setting in (["methods_table","results_text"] if forest=="Catuaba" else ["reported"]):
                if forest=="Catuaba":
                    held["effort_ratio"]=.25 if setting=="methods_table" else .625
                held["q"]=layers.equal_effort_obs(held)
                donor["q"]=layers.equal_effort_obs(donor)
                prior=donor.groupby("species").q.mean()
                held["other_forest"]=held.species.map(prior)
                key=dict(source=source,forest=forest,method=method,cutoff=cutoff,effort=setting)
                def record(rows,suite,model,values,train_count=None,perm=False):
                    rows=rows.sort_values("species") if np.isscalar(values) else rows
                    values=np.broadcast_to(np.asarray(values),(len(rows),))
                    if len(rows)<2:
                        return
                    result=measures(rows.q,values)
                    score.append(dict(**key,suite=suite,model=model,species=len(rows),training_species=train_count,
                                      label_shuffle_p=shuffle_p(rows.q,values,1009+cutoff) if perm else np.nan,**result))
                    p_rows.extend(dict(**key,suite=suite,model=model,species=sp,
                                       observed=q,predicted=p) for sp,q,p in zip(rows.species,rows.q,values))
                known=held.dropna(subset="other_forest")
                record(known,"observed","shared_layer",.5)
                record(known,"observed","other_forest",known.other_forest,perm=True)
                # Matched target rosters per suite. Both species and location held out of the functional model.
                for suite,cols in [("diet",layers.FOOD),("full",layers.SUITES[method]["joint"])]:
                    test=layers.eligible(held,method,cols,cutoff)
                    train=layers.eligible(donor,method,cols,cutoff)
                    train=train[~train.species.isin(held.species)]
                    if len(test)<2 or train.forest.nunique()<2 or train.species.nunique()<3:
                        continue
                    assert set(train.species).isdisjoint(test.species)
                    models={name:expit(layers.fitted(train,name,cols,cov)(test))
                            for name in ["phylogeny_mass","ecology"]}
                    for roster,rows in [("all",test),("with_donor",test.dropna(subset="other_forest"))]:
                        if len(rows)<2:continue
                        label=suite+"_"+roster
                        idx=test.index.get_indexer(rows.index)
                        record(rows,label,"shared_layer",.5)
                        for name,q in models.items():
                            record(rows,label,name,q[idx],train.species.nunique())
                        if roster=="with_donor":
                            record(rows,label,"other_forest",rows.other_forest)
                            record(rows,label,"half_ecology_half_observed",(rows.other_forest+models["ecology"][idx])/2)
                for roster in ["original","common_external"]:
                    h=pred[pred.roster.eq(roster)&pred.region.eq(REGIONS[forest])]
                    h=h.pivot(index=["species","label"],columns="model",values="p_open").reset_index()
                    match=held.merge(h,on="species",validate="one_to_one")
                    for m in ["B","wing"]:
                        if len(match)<2:continue
                        pairs=list(combinations(match.itertuples(),2))
                        cross=[(a,b) for a,b in pairs if a.label!=b.label]
                        signs=[np.sign((getattr(a,m)-getattr(b,m))*(a.q-b.q)) for a,b in cross if abs(a.q-b.q)>1e-10]
                        g_scores.append(dict(**key,roster=roster,model=m,species=len(match),
                             open_species=match.label.eq("open").sum(),narrow_species=match.label.eq("narrow").sum(),
                             cross_pairs=len(signs),cross_concordance=np.mean((np.asarray(signs)+1)/2) if signs else np.nan,
                             all_concordance=measures(match.q,match[m])["concordance"]))
                named=held.set_index("species")
                for a in atlas.itertuples():
                    if a.a in named.index and a.b in named.index and min(a.markers_a,a.markers_b)>0:
                        v,z=named.loc[a.a],named.loc[a.b]
                        sisters.append(dict(**key,a=a.a,b=a.b,sister_trees=a.sister_trees,
                                      lower_a=v.low,upper_a=v.high,lower_b=z.low,upper_b=z.high,
                                      q_a=v.q,q_b=z.q,signed_gap=z.q-v.q))
    for name,rows in [("predictions",p_rows),("scores",score),("guild_layer_transfer",g_scores),("sister_layers",sisters)]:
        pd.DataFrame(rows).to_csv(HERE/(name+".csv"),index=False,float_format="%.10g")


if __name__=="__main__":
    main()

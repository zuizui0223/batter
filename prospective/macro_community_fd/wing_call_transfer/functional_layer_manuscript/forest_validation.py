"""Matched trait increments for unknown forests and unknown species; external forests never train a model."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import expit

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"resource_climate_layers"))
import layers

CONTINENT = dict(Amana="South_America", BDFFP="South_America", RioDoce="South_America",
                 Catuaba="South_America", Nouragues="South_America", Greensboro="North_America",
                 Bavarian="Europe", Aargau="Europe", Thayatal="Europe", Belarus_E1="Europe",
                 Makiling="Asia", Palanan="Asia")
BLOCKS = {"calls":layers.VOICE, "foraging_mode":layers.MODE, "main_prey":layers.PREY,
          "diet_composition":layers.FOOD, "diet_breadth":["det_diet_breadth_n"],
          "basilar_length":["log_basilar_mm"],"cochlear_turns":["cochlear_turns"]}


def data(mass="audited"):
    t=pd.read_csv(HERE/"traits.csv")
    tree=np.load(HERE/"phylogeny.npz")
    t["tip"]=t.species.map(dict(zip(tree["names"],range(len(tree["names"])))))
    for k in ["adult_mass_g","AR","WL_N_m2","PF","duration","Band","basilar_mm","regional_AR"]:
        t["log_"+k]=np.log(t[k].where(t[k]>0))
    if mass=="audited":
        t["log_adult_mass_g"]=np.log(t.analysis_mass_g)
    elif mass=="exclude_flags":
        t["log_adult_mass_g"]=t.log_adult_mass_g.mask(t.flag)
    elif mass!="source":
        raise ValueError(mass)
    t["mode"]=t.guild.map(dict(OA="aerial",EA="aerial",ET="trawl",NG="glean",NF="flutter"))
    for k in ["trawl","glean","flutter"]:
        t["mode_"+k]=t["mode"].eq(k).astype(float).where(t["mode"].notna())
    all_rows=pd.read_csv(HERE/"field.csv").merge(t,on="species",validate="many_to_one")
    all_rows["continent"]=all_rows.forest.map(CONTINENT)
    assert all_rows.continent.notna().all()
    # The reused fitter computes these centers for the interaction model only.
    # No climate columns enter this within-forest endpoint or any design matrix.
    all_rows[layers.CLIMATE]=0.
    return all_rows,tree["cov"]


def evaluate(test, eta, endpoint):
    if endpoint=="buzz":
        test=test.assign(low=test.buzz_low,high=test.buzz_high)
    return layers.metrics(test,eta)


def run(mass="audited"):
    rows,cov=data(mass)
    access=[];scores=[];predictions=[]
    suites=[(trait,block,prior,name)
            for trait,block in BLOCKS.items()
            for prior,name in [([],"mass"),(layers.FLIGHT,"wing")]]
    suites += [("calls",layers.VOICE,["log_regional_AR"],"regional_aspect")]
    # Full and leave-one-block-out contrasts on an identical joint sample.
    for trait in ["calls","foraging_mode","main_prey"]:
        other=[col for k in ["calls","foraging_mode","main_prey"] if k!=trait for col in BLOCKS[k]]
        suites.append((trait,BLOCKS[trait],layers.FLIGHT+other,"other_functional_blocks"))
    for (method,forest),target in rows.groupby(["method","forest"]):
        for level in ["forest","continent"]:
            donor=rows[rows.source.eq("core")&rows.method.eq(method)&rows.forest.ne(forest)]
            if level=="continent":
                donor=donor[donor.continent.ne(CONTINENT[forest])]
            for cutoff in [5,10]:
                hold=target[target.high+target.low>=cutoff]
                for trait,block,prior,name in suites:
                    cols=prior+block
                    required=["tip","log_adult_mass_g",*cols]
                    test=hold.dropna(subset=required).sort_values("species")
                    train=donor[(donor.low+donor.high>=cutoff)&~donor.species.isin(test.species)].dropna(subset=required)
                    train=train.sort_values(["forest","species"])
                    assert set(test.species).isdisjoint(train.species) and forest not in set(train.forest)
                    key=dict(source=target.source.iat[0],method=method,forest=forest,split=level,
                             cutoff=cutoff,trait=trait,baseline=name)
                    varying=[k for k in block if train[k].nunique()>1]
                    ntrain=train.species.nunique()
                    status=("short_test" if len(test)<2 else "short_train" if ntrain<3 or train.forest.nunique()<2
                            else "constant_training_block" if not varying
                            else "constant_test_block" if not any(test[k].nunique()>1 for k in varying)
                            else "scored")
                    access.append(dict(**key,available=len(hold),test=len(test),train_species=ntrain,
                                       train_forests=train.forest.nunique(),varying_columns="|".join(varying),status=status))
                    if status!="scored": continue
                    eta=[layers.fitted(train,"ecology",b,cov)(test) for b in (prior,cols)]
                    for endpoint,active in [("activity",np.ones(len(test),dtype=bool)),
                                            ("buzz",(test.buzz_low+test.buzz_high>=cutoff).to_numpy())]:
                        if active.sum()<2:continue
                        take=test.loc[active]
                        if not any(take[k].nunique()>1 for k in varying):
                            continue
                        null,new=[evaluate(take,v[active],endpoint) for v in eta]
                        scores.append(dict(**key,endpoint=endpoint,species=int(active.sum()),
                                           zero_gap_mae=evaluate(take,np.zeros(len(take)),endpoint)["signed_gap_mae"],
                                           **{"reference_"+k:v for k,v in null.items()},
                                           **{"model_"+k:v for k,v in new.items()},
                                           gap_gain=null["signed_gap_mae"]-new["signed_gap_mae"],
                                           logloss_gain=null["logloss"]-new["logloss"]))
                        actual=take[["low","high"] if endpoint=="activity" else ["buzz_low","buzz_high"]].values
                        predictions.extend(dict(**key,endpoint=endpoint,species=species,low=obs[0],high=obs[1],
                                                effort_ratio=eff,ref_upper=ref,model_upper=newval)
                                           for species,obs,eff,ref,newval in zip(take.species,actual,take.effort_ratio,
                                                                                expit(eta[0][active]),expit(eta[1][active])))
    coverage=pd.DataFrame(access);detail=pd.DataFrame(scores);pred=pd.DataFrame(predictions)
    if mass!="audited":
        return detail.assign(mass=mass)
    for name,df in [("coverage",coverage),("scores",detail),("predictions",pred)]:
        df.to_csv(HERE/(name+".csv"),index=False,float_format="%.10g")
    groups=["source","method","split","cutoff","trait","baseline","endpoint"]
    summary=detail.groupby(groups,as_index=False).agg(forests=("forest","nunique"),
                  mean_gap_gain=("gap_gain","mean"),mean_ref_gap=("reference_signed_gap_mae","mean"),
                  mean_logloss_gain=("logloss_gain","mean"),improved_forests=("gap_gain",lambda x:int((x>1e-10).sum())))
    summary.to_csv(HERE/"summary.csv",index=False,float_format="%.10g")
    return detail.assign(mass=mass)


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument("--mass-sensitivity",action="store_true")
    if parser.parse_args().mass_sensitivity:
        pd.concat([run(m) for m in ["source","exclude_flags"]]).to_csv(
            HERE/"mass_sensitivity.csv",index=False,float_format="%.10g")
    else:
        run()

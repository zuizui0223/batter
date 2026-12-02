"""Independent arithmetic and source-to-manuscript checks for the final tables."""
from pathlib import Path
import re
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
read=lambda name:pd.read_csv(HERE/(name+".csv"))
s=read("component_scores")
assert np.allclose(s.brier_allocation,s.mean_bias_sq+s.centered_mse)
orig=s.query("domain=='original' and split=='forest' and model in ['all','wing']")
g=orig[orig.source.eq("core")].groupby(["cutoff","model"]).mean(numeric_only=True)
gain=g.loc[(5,"wing")]-g.loc[(5,"all")]
assert round(100*gain.mean_bias_sq/gain.brier_allocation)==81
for r in read("conditional_null").itertuples():
    observed=orig[(orig.source==r.source)&(orig.cutoff==r.cutoff)]
    if r.source=="extension":observed=observed[observed.forest=="Apennines"]
    v=observed.groupby("model")[r.metric].mean()
    assert np.isclose(v["wing"]-v["all"],r.observed_gain,atol=5e-8)
    sim=read("conditional_null_draws")
    sim=sim[(sim.source==r.source)&(sim.cutoff==r.cutoff)&(sim.draw>=0)]
    assert len(sim)==399 and np.isclose((1+(sim[r.metric]>=r.observed_gain).sum())/400,r.tail_fraction)
src=read("italy_passes")
assert src.passes.sum()==1301 and src.taxon.nunique()==17 and src[src.exact_species].taxon.nunique()==10
prey=read("italy_structure_prey")
assert prey.Total_individuals.sum()==1123 and prey.n_traps.sum()==40
roster=read("resource_roster")
scores=read("resource_scores")
raw=src[src.exact_species].copy()
raw["species"]=raw.taxon.str.lower().str.replace(" ","_")
q=raw.pivot(index=["plot","species"],columns="layer",values="passes").reset_index()
predictions=read("species_predictions").query("model=='all' and forest=='Apennines' and split=='forest'")
food=prey.pivot(index="plot",columns="layer",values=["moths","flies"])
for (cutoff,beta),g in scores.groupby(["cutoff","beta"]):
    r=roster[roster.cutoff==cutoff]
    f=q.merge(r[["species","moth_weight","fly_weight"]],on="species")
    f=f.merge(predictions[predictions.cutoff==cutoff][["species","pred_upper"]],on="species")
    f=f[f.ground+f.canopy>0].copy()
    for kind,weight in [("moths","moth_weight"),("flies","fly_weight")]:
        ratios=(food[(kind,"canopy")]+.5)/(food[(kind,"ground")]+.5)
        f[kind]=f["plot"].map(ratios)**(beta*f[weight])
    odds=f.pred_upper/(1-f.pred_upper)*f.moths*f.flies
    f["prob"]=odds/(1+odds)
    share=f.canopy/(f.canopy+f.ground)
    f["loss"]=-share*np.log(f.prob)-(1-share)*np.log(1-f.prob)
    f["err"]=f.prob-(f.canopy+.5)/(f.canopy+f.ground+1)
    pair=[]
    for _,x in f.groupby("plot"):
        if len(x)>1:
            e=x.err.to_numpy()
            pair.append(np.abs(np.subtract.outer(e,e)[np.triu_indices(len(e),1)]).mean())
    ref=g[g.scenario=="plot_prey"].iloc[0]
    assert len(pair)==ref.pair_plots and len(f)==ref.positive_cells
    assert np.isclose(np.mean(pair),ref.gap_mae) and np.isclose(f.groupby("plot").loss.mean().mean(),ref.logloss)
e=read("expanded_evolution")
old=pd.read_csv(HERE.parent.parent/"sister_species_layers/vertical_models.csv")
old=old[(old.cutoff==5)&(old.trees=="mean20")&(old.effective_count_cap==30)&(old.excluded_forest=="all")].set_index("method")
back=e[e.roster=="core"].set_index("method")
keys=["species","rows","forests","gain_2logL_over_BM","bootstrap_BM_p","bootstrap_independent_p"]
assert np.allclose(old.sort_index()[keys],back.sort_index()[keys])
from evolution import inputs
f=inputs()
with np.load(HERE/"expanded_node_ages.npz") as tree:
    assert np.allclose(tree["ages_ma"],tree["ages_ma"].transpose(0,2,1))
    f=f[(f.low+f.high>=5)&f.species.isin(tree["names"])]
assert (f.species.nunique(),f.forest.nunique())==(89,13)
sis=read("expanded_sister_coverage").query("both_have_markers and minimum_records>=5")
assert len(sis)==5 and sis.groupby(["a","b"]).forest.nunique().sort_values().tolist()==[1,1,3]
for path in [HERE/"README.md",HERE/"MANUSCRIPT_EN.md",HERE.parent/"MANUSCRIPT_JA.md",HERE.parent/"README.md"]:
    for link in re.findall(r'\]\(([^)]+)\)',path.read_text(encoding="utf-8")):
        if not link.startswith(("https://","#")):
            assert (path.parent/link).exists(),(path.name,link)
print("Sources, score identities, all resource specifications at the primary and sensitivity coefficients, evolutionary replay, sister counts and local manuscript links verified.")

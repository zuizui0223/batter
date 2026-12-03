"""Resource matches and independent-forest comparisons on the frozen plant-feeder roster."""
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.special import betainc
from scipy.stats import beta
from threadpoolctl import threadpool_limits

from reversals import BASE, HERE, MODELS, covariance, panel, supported
from analysis import fit_predict, kernel
from scipy.linalg import cho_factor, cho_solve
from scipy.special import ndtr

FOCAL = ["artibeus_lituratus", "sturnira_lilium"]
RENAMES = {"dermanura_cinerea": "artibeus_cinereus", "vampyressa_pusilla": "vampyressa_pusila"}
INTEGRATED = BASE.parent.parent / "integrated_layer_transfer"


def tables():
    master = pd.concat([pd.read_csv(BASE / f) for f in ["capture_inventory.csv", "southern_inventory.csv"]])
    trait_groups = master.groupby("species")[["plant", "AR"]]
    assert trait_groups.nunique().le(1).all().all()
    traits = trait_groups.first().reset_index()
    # Use the source-name crosswalk from the earlier import of the appendix.
    names = pd.read_csv(INTEGRATED / "external.csv").query("forest == 'Amana'")[["source_taxon", "species"]]
    annex = pd.read_csv(INTEGRATED / "amana_annex.csv").merge(names, validate="one_to_one", on="source_taxon")
    assert len(annex) == 60
    season = pd.read_csv(HERE / "amana_season_supply.csv")
    rows = []
    for cell in season.itertuples():
        prefix = cell.habitat + "_" + cell.season
        t = annex[["species", prefix + "_low"]].rename(columns={prefix + "_low": "low"})
        t["high"] = annex[prefix + "_high"] if cell.both_nets else np.nan
        t["effort_ratio"] = .3 if cell.both_nets else np.nan
        rows.append(t.assign(habitat=cell.habitat, season=cell.season,
                             supply_A=cell.A_axis_high_caption_low, supply_B=cell.B_axis_low_caption_high))
    cells = pd.concat(rows, ignore_index=True)
    cells.to_csv(HERE / "amana_matched_cells.csv", index=False)
    tf = cells.query("habitat == 'tf'").groupby("species")[["low", "high"]].sum().reset_index()
    salto = pd.read_csv(HERE / "salto_captures.csv")
    references = set(traits.species)
    # Apply a synonym only when it is the extant roster name.
    renames = {k:v for k,v in RENAMES.items() if v in references and k not in references}
    salto.species = salto.species.replace(renames)
    assert salto.species.is_unique
    s = pd.concat([tf.assign(forest="Amana_TF", effort_ratio=.3),
                   salto.assign(forest="SaltoMorato", effort_ratio=1)], ignore_index=True)
    s = s.merge(traits, on="species", how="left", validate="many_to_one")
    s["n"] = s.low + s.high
    c = s.n.clip(upper=30) / s.n.replace(0, np.nan)
    s["y"] = np.log((s.high*c+.5)/(s.low*c+.5)/s.effort_ratio)
    s["x"] = np.log(s.AR/6)/.2
    return s, renames


def greater(a, b, capped=False):
    """Exact conditional P(theta_a > theta_b) for independently sampled counts in one forest."""
    def pars(r):
        scaling = min(1, 30/(r.high+r.low)) if capped else 1
        return .5+r.high*scaling, .5+r.low*scaling
    a1,a2 = pars(a)
    b1,b2 = pars(b)
    # Integrating in uniform quantile space also handles boundary counts and large N.
    return quad(lambda q: betainc(b1,b2,beta.ppf(q,a1,a2)), 0, 1, epsabs=1e-8)[0]


def pair_comparison(first, second, species_a, species_b):
    a,b = first.loc[species_a], first.loc[species_b]
    c,d = second.loc[species_a], second.loc[species_b]
    gap_f,gap_g = a.y-b.y, c.y-d.y
    result = dict(a=species_a, b=species_b, gap_f=gap_f, gap_g=gap_g,
                  reversal=np.nan if min(abs(gap_f),abs(gap_g))<1e-10 else int(gap_f*gap_g<0),
                  min_n=min(a.n,b.n,c.n,d.n), min_plant=min(a.plant,b.plant,c.plant,d.plant))
    for cap,label in [(False,"full"),(True,"cap30")]:
        q,r = greater(a,b,cap), greater(c,d,cap)
        result.update({f"p_a_above_f_{label}":q, f"p_a_above_g_{label}":r,
                       f"p_reversal_{label}":q*(1-r)+(1-q)*r})
    return result


def test_matches(s,renames):
    valid = s.query("n >= 5 and plant > 50")
    tf,salto = [valid.query("forest == @f").set_index("species") for f in ("Amana_TF","SaltoMorato")]
    records = []
    for a,b in combinations(sorted(set(tf.index)&set(salto.index)),2):
        scope = "two_resource_landscapes" if tf.loc[[a,b],"AR"].notna().all() else "additional_without_wing"
        records.append(dict(f="Amana_TF",g="SaltoMorato",scope=scope,
                            **pair_comparison(tf,salto,a,b)))
    # Focal pair was named in the earlier PR before recovering Salto.
    for f,old in panel(50,5).groupby("forest"):
        old=old.set_index("species")
        if set(FOCAL)<=set(old.index):
            records.append(dict(f=f,g="SaltoMorato",scope="earlier_focal_pair",
                                **pair_comparison(old,salto,*FOCAL)))
    # The prior manuscript also named this congeneric pair. A. obscurus has no wing
    # value in the frozen table, but its observations can still test the rank itself.
    congeners = ["artibeus_lituratus","artibeus_obscurus"]
    prior = pd.concat([pd.read_csv(BASE / f) for f in ["capture_inventory.csv","southern_inventory.csv"]])
    prior = prior[prior.species.isin(congeners)].copy()
    prior["n"] = prior.low+prior.high
    prior = prior[prior.n.ge(5)].copy()
    mult = prior.n.clip(upper=30)/prior.n
    prior["y"] = np.log((prior.high*mult+.5)/(prior.low*mult+.5)/prior.effort_ratio)
    for forest,group in prior.groupby("forest"):
        if len(group)==2:
            records.append(dict(f=forest,g="SaltoMorato",scope="earlier_congeneric_pair_no_wing",
                                **pair_comparison(group.set_index("species"),salto,*congeners)))
    pd.DataFrame(records).to_csv(HERE/"matched_pair_ranks.csv",index=False,float_format="%.9g")

    supply = pd.read_csv(HERE/"amana_genus_supply.csv").query("habitat == 'tf' and transect == 'matrix'")
    diet = pd.read_csv(HERE/"salto_diet_genus.csv").set_index("species").rename(index=renames)
    di = tf.join(diet,how="left")
    for layer in ("low","high"):
        resource = supply.query("layer == @layer").set_index("genus").mean_fruiting_plants
        di["weighted_"+layer] = di[resource.index].mul(resource).sum(axis=1,min_count=len(resource))/di.all_interactions
    di["diet_fraction_measured_genera"]=di[supply.genus].sum(axis=1,min_count=4)/di.all_interactions
    ok = (di.weighted_high>0)&(di.weighted_low>0)
    di.loc[ok,"log_resource_ratio"]=np.log(di.loc[ok,"weighted_high"]/di.loc[ok,"weighted_low"])
    di.loc[ok,"diet_only_ratio"]=np.log((di.loc[ok,"cecropia"]+di.loc[ok,"ficus"])/
                                        (di.loc[ok,"vismia"]+di.loc[ok,"piper"]))
    di[["low","high","plant","AR","y","all_interactions","diet_fraction_measured_genera",
        "weighted_low","weighted_high","log_resource_ratio","diet_only_ratio"]].to_csv(HERE/"amana_diet_prediction.csv",float_format="%.9g")
    # One-way out-of-forest estimates on exactly the same species as the resource score.
    k = covariance()
    old = panel(50,5)
    tr = old[old.forest.ne("Amana") & old.height.notna()]
    te = di[ok].reset_index()
    assert supported(tr)
    compare = te.AR.notna() & te.species.isin(k.index)
    # The shared additive height cancels in within-forest differences in BM and wing.
    # The interaction is evaluated at both limits of the authors' 15–35 m field range.
    for model,ht,name in [("BM",20,"BM"),("wing",20,"wing"),("interaction",15,"interaction_15m"),
                          ("interaction",35,"interaction_35m")]:
        te.loc[compare,name] = fit_predict(tr,te[compare].assign(z=(ht-20)/10),k,model)
    cols = ["y","BM","wing","interaction_15m","interaction_35m","log_resource_ratio","diet_only_ratio"]
    rows = []
    for a,b in combinations(te.itertuples(),2):
        row = dict(a=a.species,b=b.species,min_n=min(a.n,b.n),min_plant=min(a.plant,b.plant))
        for name in cols:
            row[name+"_gap"] = getattr(a,name)-getattr(b,name)
        row["p_a_above_full"]=greater(a,b)
        rows.append(row)
    pd.DataFrame(rows).to_csv(HERE/"amana_direction_checks.csv",index=False,float_format="%.9g")

    # A geographically new test of the previously identified focal pair. No Salto counts
    # enter the model mean. Variance conditions on the test count precision, as in the benchmark.
    tr = old.dropna(subset=["height"])
    assert not tr.forest.eq("SaltoMorato").any() and supported(tr)
    focus = salto.loc[FOCAL].reset_index()
    contrast = np.array([1.,-1.])
    rows = []
    for height in [12,20,25]:
        te = focus.assign(z=(height-20)/10)
        for model in MODELS:
            fac = cho_factor(kernel(tr,tr,k,model)+np.diag(tr.noise),lower=True)
            cross = kernel(te,tr,k,model,shared_forest=False)
            gap = contrast@cross@cho_solve(fac,tr.y)
            noise = .5+4/(te.n.clip(upper=30)+1)
            cov = kernel(te,te,k,model)+np.diag(noise)-cross@cho_solve(fac,cross.T)
            p = ndtr(gap/np.sqrt(contrast@cov@contrast))
            rows.append(dict(field_height_scenario_m=height,model=model,train_forests=tr.forest.nunique(),
                             predicted_logodds_gap=gap,p_lituratus_above=p,observed_gap=contrast@te.y))
    pd.DataFrame(rows).to_csv(HERE/"salto_external_forecast.csv",index=False,float_format="%.9g")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        test_matches(*tables())

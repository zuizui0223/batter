"""Cross-study rank transfer. Run with Python, NumPy and pandas."""
import itertools
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[2] / "prospective/macro_community_fd/wing_call_transfer"
MAN = BASE / "functional_layer_manuscript"
PAIR = MAN / "all_pair_layer_transfer"
FRUIT = set("carollia rhinophylla artibeus chiroderma ectophylla mesophylla platyrrhinus sturnira uroderma vampyressa vampyrodes".split())
ID = ["a", "b"]
SITE = ["forest", "season"]
DONORS = set("Amana BDFFP Caparu Catuaba Dzibilchaltun Guacharacal Madre_Selva Mocoa Paracou Paranapiacaba PedrasGrandes Pinkaiti RioDoce Rio_Itaya SaltoMorato".split())


def write(df, name):
    df.to_csv(HERE / (name + ".csv"), index=False, float_format="%.9g", lineterminator="\n")


def genus(s):
    return s.split("_")[0]


def donor_panel(field, labels, cutoff):
    field = field.loc[(field.method == "capture") & field.forest.isin(DONORS)
                      & field.species.isin(labels) & (field.effort_ratio > 0)].copy()
    n = field.low + field.high
    field = field.loc[n >= cutoff].copy()
    n = field.low + field.high
    eff = n.clip(upper=30)
    field["logodds"] = np.log((eff * field.high / n + .5) / (eff * field.low / n + .5)) - np.log(field.effort_ratio)
    assert not field.duplicated(["forest", "condition", "species"]).any()
    rows = []
    for (forest, condition), group in field.groupby(["forest", "condition"]):
        for a, b in itertools.combinations(group.sort_values("species").itertuples(), 2):
            rows.append((a.species, b.species, forest, condition, b.logodds - a.logodds))
    values = pd.DataFrame(rows, columns=ID + ["donor", "condition", "delta"])
    return values.groupby(ID + ["donor"], as_index=False).delta.mean()


def target_panel(heights, masses):
    rows = []
    for (forest, season), g in heights.groupby(SITE):
        for a, b in itertools.combinations(g.sort_values("species").itertuples(), 2):
            rows.append((forest, season, a.species, b.species, b.food_m - a.food_m,
                         b.capture_m - a.capture_m, min(a.tissue_n, b.tissue_n),
                         masses.get(b.species, np.nan) - masses.get(a.species, np.nan),
                         genus(a.species) == genus(b.species), {genus(a.species), genus(b.species)} <= FRUIT))
    return pd.DataFrame(rows, columns=SITE + ID + ["food_delta", "local_delta", "min_tissue", "mass_delta", "congeneric", "fruit"])


def join(panel, targets):
    est = panel.groupby(ID, as_index=False).agg(donor_delta=("delta", "mean"), n_donors=("donor", "size"),
                                                donors=("donor", lambda s: "|".join(sorted(s))))
    return targets.merge(est[est.n_donors >= 3], on=ID, validate="many_to_one").dropna(subset=["food_delta"]).reset_index(drop=True)


def credit(pred, obs, tol=1, pred_tol=1e-12):
    pred, obs = np.asarray(pred), np.asarray(obs)
    return np.where((abs(obs) <= tol) | (abs(pred) <= pred_tol), .5, (pred * obs > 0).astype(float))


def weights(df):
    bypair = df.groupby(["forest"] + ID).a.transform("size")
    npairs = df[["forest"] + ID].drop_duplicates().groupby("forest").size()
    return (1 / bypair / df.forest.map(npairs) / df.forest.nunique()).to_numpy()


def summarize(rows, name, tol=1):
    results = []
    if rows.empty:
        return results
    for site in ["both", *sorted(rows.forest.unique())]:
        g = rows if site == "both" else rows[rows.forest == site]
        def avg(sub, col, predtol):
            return float(weights(sub) @ credit(sub[col], sub.food_delta, tol, predtol)) if len(sub) else np.nan
        mass = g.dropna(subset=["mass_delta"])
        local = g.dropna(subset=["local_delta"])
        results.append(dict(test=name, forest=site, species=len(set(g.a) | set(g.b)),
                            dyads=len(g[ID].drop_duplicates()), site_dyads=len(g[["forest"] + ID].drop_duplicates()),
                            pair_seasons=len(g), both_season_site_dyads=int((g.groupby(["forest"]+ID).size() == 2).sum()),
                            donor_forests=len(set("|".join(g.donors).split("|"))), agreement=avg(g,"donor_delta",1e-12),
                            mass_matched_n=len(mass), donor_on_mass=avg(mass,"donor_delta",1e-12),
                            mass=avg(mass,"mass_delta",1e-12), local_matched_n=len(local),
                            donor_on_local=avg(local,"donor_delta",1e-12), local=avg(local,"local_delta",tol)))
    return results


def restricted_null(rows, heights):
    panel = heights.pivot(index="species", columns=SITE, values="food_m").sort_index(axis=1)
    names = sorted(set(rows.a) | set(rows.b))
    arr = panel.loc[names].to_numpy()
    blocks = {}
    for i, name in enumerate(names):
        blocks.setdefault((genus(name), tuple(np.isfinite(arr[i]))), []).append(i)
    mov = [v for v in blocks.values() if len(v) > 1]
    count = math.prod(math.factorial(len(v)) for v in mov)
    ai, bi = [np.array([names.index(s) for s in rows[col]]) for col in ID]
    si = np.array([panel.columns.get_loc((r.forest, r.season)) for r in rows.itertuples()])
    pred, w = rows.donor_delta.to_numpy(), weights(rows)
    def score(ix):
        obs = arr[ix[bi], si] - arr[ix[ai], si]
        assert np.isfinite(obs).all()
        return float(w @ credit(pred, obs))
    ix = np.arange(len(names))
    current = score(ix)
    rng = np.random.default_rng(104)
    exact = count <= 50000
    orders = itertools.product(*(itertools.permutations(b) for b in mov)) if exact else (
        [rng.permutation(b) for b in mov] for _ in range(9999))
    sims = []
    for combos in orders:
        for block, order in zip(mov, combos):
            ix[block] = order
        sims.append(score(ix))
    exceed = int((np.asarray(sims) >= current - 1e-12).sum())
    movable = {i for b in mov for i in b}
    return dict(observed=current, null_mean=float(np.mean(sims)), configurations=count,
                draws=len(sims), exact=exact, upper_rank=(exceed + int(not exact))/(len(sims)+int(not exact)),
                movable_blocks=[[names[i] for i in b] for b in mov],
                affected_pair_seasons=sum(int(a in movable or b in movable) for a,b in zip(ai,bi)))


def brownian(rows, heights, masses):
    archive = np.load(PAIR / "node_ages.npz")
    tree_names = list(archive["names"])
    rng = np.random.default_rng(104)
    results = []
    for forest, sub in rows.groupby("forest"):
        hm = heights[heights.forest == forest].pivot(index="species", columns="season", values="food_m").dropna().mean(axis=1)
        ok = set(hm.index) & set(masses.dropna().index) & set(tree_names)
        dy = sub[sub.a.isin(ok) & sub.b.isin(ok)].drop_duplicates(ID)
        names = sorted(set(dy.a) | set(dy.b))
        if len(names) < 4:
            results.append(dict(forest=forest, species=len(names), dyads=len(dy), estimable=False))
            continue
        idx = [tree_names.index(s) for s in names]
        ai, bi = [np.array([names.index(s) for s in dy[k]]) for k in ID]
        pred = dy.donor_delta.to_numpy()
        X = np.column_stack((np.ones(len(names)), np.log(masses.loc[names].to_numpy())))
        y = hm.loc[names].to_numpy()
        observed = float(credit(pred, y[bi]-y[ai]).mean())
        for tree, age in zip(archive["draw_indices"],archive["ages_ma"]):
            # On an ultrametric tree covariance is root age minus MRCA age.
            # Using the full archive's crown affects only the fitted intercept.
            cov = age.max() - age[np.ix_(idx, idx)]
            L = np.linalg.cholesky(cov)
            Xw, yw = np.linalg.solve(L,X), np.linalg.solve(L,y)
            Q = np.linalg.qr(Xw, mode="complete")[0]
            fitted = Q[:,:2] @ (Q[:,:2].T @ yw)
            resid = np.linalg.norm(yw-fitted)
            if resid < 1e-12:
                results.append(dict(forest=forest, tree_draw=int(tree), species=len(names), dyads=len(dy), estimable=False))
                continue
            U = rng.normal(size=(len(names)-2,999))
            U /= np.linalg.norm(U,axis=0)
            sim = L @ (fitted[:,None] + resid * Q[:,2:] @ U)
            totals = credit(pred[:,None], sim[bi]-sim[ai]).mean(axis=0)
            results.append(dict(forest=forest, tree_draw=int(tree), species=len(names), dyads=len(dy), estimable=True,
                                observed=observed, null_mean=totals.mean(), upper_rank=(1+(totals>=observed-1e-12).sum())/1000))
    return pd.DataFrame(results)


def main():
    heights = pd.read_csv(HERE / "external_heights.csv")
    ref = pd.read_csv(BASE / "sister_vertical_contact/macro_traits/rex_figures_species.csv").rename(columns={"species_reported":"species"})
    assert not heights.duplicated(SITE+["species"]).any()
    assert set(map(tuple, heights[SITE+["species"]].values)) == set(map(tuple, ref[SITE+["species"]].values))
    field = pd.read_csv(PAIR / "field_inventory.csv")
    masses = pd.read_csv(MAN / "mass_audit.csv").set_index("species").analysis_mass_g
    assert masses.index.is_unique and (masses.dropna()>0).all()
    targets = target_panel(heights, masses)
    panels = {n:donor_panel(field, heights.species.unique(), n) for n in (5,10)}
    rows = join(panels[5], targets)
    write(rows.assign(donor_credit=credit(rows.donor_delta,rows.food_delta)), "pair_scores")
    write(panels[5],"donor_estimates")
    summary = []
    for name, dat, tol in [("primary",rows,1),("cutoff10",join(panels[10],targets),1),
                            ("tissue3",rows[rows.min_tissue >= 3],1),("tol0.5",rows,.5),("tol2",rows,2),
                            ("congeneric",rows[rows.congeneric],1),("fruit",rows[rows.fruit],1),
                            ("both_seasons",rows[rows.groupby(["forest"]+ID).a.transform("size")==2],1)]:
        summary.extend(summarize(dat,name,tol))
    # Post-primary diagnostic: competing directional predictions on the same pairs.
    discordant = rows[(rows.donor_delta * rows.mass_delta) < 0]
    write(pd.DataFrame(summarize(discordant, "opposed_predictions")), "discordant")
    write(pd.DataFrame(summary),"summary")
    omit = []
    for forest in sorted(set(panels[5].donor)):
        omit.extend(summarize(join(panels[5][panels[5].donor != forest], targets), "omit_donor_" + forest))
    for gn in sorted({genus(s) for s in set(rows.a)|set(rows.b)}):
        omit.extend(summarize(rows[(rows.a.map(genus)!=gn)&(rows.b.map(genus)!=gn)],"omit_genus_" + gn))
    write(pd.DataFrame(omit),"omissions")
    coverage = heights.copy()
    exposed = {(r.forest,r.season,s) for r in rows.itertuples() for s in (r.a,r.b)}
    coverage["scored"] = [(r.forest,r.season,r.species) in exposed for r in heights.itertuples()]
    coverage["in_donor_inventory"] = coverage.species.isin(field[(field.method=="capture")&field.forest.isin(DONORS)].species)
    write(coverage,"coverage")
    (HERE/"genus_null.json").write_text(json.dumps(restricted_null(rows,heights),indent=2)+"\n",encoding="utf-8")
    write(brownian(rows,heights,masses),"brownian")
    print(pd.DataFrame(summary).query("test in ['primary','congeneric','fruit']")[["test","forest","species","dyads","pair_seasons","agreement","donor_on_mass","mass","local"]].to_string(index=False))


if __name__ == "__main__":
    main()

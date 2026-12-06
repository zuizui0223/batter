"""Reconcile the uploaded vertical-use DB with the frozen capture inputs.

Read-only with respect to both inputs.  No statistical model is fitted.
Usage: python audit_capture_db.py DB_DIR REPO_DIR OUTPUT_DIR
"""
from pathlib import Path
from hashlib import sha256
import argparse
import json

import numpy as np
import pandas as pd


def audit(db, repo, out):
    out.mkdir(parents=True, exist_ok=True)
    frozen = repo / "prospective/voice_vegetation_validation/capture_reproduction"
    keys = ["forest", "method", "condition", "species"]
    counts = pd.read_csv(db / "layer_counts.csv")
    sites = pd.read_csv(db / "sites.csv")
    species = pd.read_csv(db / "species.csv")
    traits = pd.read_csv(db / "traits_long.csv")
    primary = pd.read_csv(db / "traits_primary.csv")
    original = pd.read_csv(frozen / "inputs/capture_panel.csv")
    roster = pd.read_csv(frozen / "inputs/species_roster.csv")
    oldsites = pd.read_csv(frozen / "inputs/vegetation_sites.csv")
    sources = pd.read_csv(db / "sources.csv").set_index("source_id")
    lock = json.loads((frozen / "inputs/source_lock.json").read_text())
    result = {"status": "PASS_WITH_DB_COMPLETENESS_LIMITS", "model_fitted": False,
              "numeric_comparison_atol": 1e-12, "numeric_comparison_rtol": 1e-12,
              "input_hashes": {}, "checks": []}
    paths = [db / f for f in ["layer_counts.csv", "sites.csv", "species.csv", "traits_long.csv",
                              "traits_primary.csv", "trait_conflicts.csv", "phylo_pairs.csv", "sources.csv"]]
    paths += [frozen / "inputs" / f for f in ["capture_panel.csv", "species_roster.csv", "vegetation_sites.csv", "source_lock.json"]]
    for path in paths:
        label = ("db/" + path.name) if path.parent == db else "frozen/" + path.name
        result["input_hashes"][label] = sha256(path.read_bytes()).hexdigest()

    def check(name, passed, **details):
        result["checks"].append(dict(name=name, passed=bool(passed), **details))

    def compare(name, a, b):
        a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
        finite = np.isfinite(a) & np.isfinite(b)
        delta = float(np.max(np.abs(a[finite] - b[finite]))) if finite.any() else None
        check(name, np.allclose(a, b, atol=1e-12, rtol=1e-12, equal_nan=True),
              n=len(a), max_abs_difference=delta)

    check("unique layer keys", not counts.duplicated(keys).any(), n=len(counts))
    joined = original.merge(counts, on=keys, how="left", suffixes=("_frozen", "_db"), indicator=True, validate="one_to_one")
    check("all frozen raw rows present", joined._merge.eq("both").all(), matched=int(joined._merge.eq("both").sum()))
    for col in ["low", "high", "effort_ratio", "records"]:
        compare("raw " + col, joined[col + "_frozen"], joined[col + "_db"])
    for col in ["source", "source_species", "tree_match"]:
        check("raw " + col, joined[col + "_frozen"].equals(joined[col + "_db"]))
    compare("source row is DB row_id minus one", joined.source_row, joined.row_id - 1)

    # Keep source identity explicit. DB primary defaults expand the mass cohort.
    rebuilt = counts.merge(sites[["forest", "gedi12km_profile", "gedi12km_alternative", "gedi12km_neighborhood"]],
                           on="forest", how="left", validate="many_to_one")
    rebuilt = rebuilt[(rebuilt.method == "capture") & rebuilt.tree_match & (rebuilt.records >= 5)
                      & rebuilt.gedi12km_profile.notna()].copy()
    for source, trait, name in [("conenna_traits", "aspect_ratio", "AR"), ("conenna_traits", "peak_frequency", "PF"),
                                ("mass_audit", "body_mass", "analysis_mass_g")]:
        tbl = traits[(traits.source_id == source) & (traits.trait == trait)][["species", "value"]]
        rebuilt = rebuilt.merge(tbl.rename(columns={"value": name}), on="species", how="left", validate="many_to_one")
        rebuilt[name + "_source_id"] = source
    base_rows = len(rebuilt)
    rebuilt = rebuilt[(rebuilt[["AR", "PF", "analysis_mass_g"]] > 0).all(axis=1)].copy()
    rebuilt = rebuilt.sort_values("row_id").reset_index(drop=True)
    rebuilt = rebuilt.merge(species[["species", "family", "genus", "in_tree_126"]], on="species", how="left", validate="many_to_one")
    rebuilt["phyllostomidae"] = rebuilt.family == "Phyllostomidae"
    rebuilt["profile"] = rebuilt.gedi12km_profile
    rebuilt["alternative"] = rebuilt.gedi12km_alternative
    rebuilt["neighborhood"] = rebuilt.gedi12km_neighborhood
    rebuilt["U"] = rebuilt.profile
    check("source-specific cohort keys", set(map(tuple, rebuilt[keys].values)) == set(map(tuple, original[keys].values)))
    check("tree membership for cohort", rebuilt.in_tree_126.all())
    result["cohort"] = dict(base_rows_before_trait_filter=base_rows, rows=len(rebuilt), species=int(rebuilt.species.nunique()),
                            forests=int(rebuilt.forest.nunique()), forest_condition_panels=int(rebuilt[["forest", "condition"]].drop_duplicates().shape[0]),
                            captures=int(rebuilt.records.sum()), phyllostomidae_species=int(rebuilt.drop_duplicates("species").phyllostomidae.sum()),
                            phyllostomidae_rows=int(rebuilt.phyllostomidae.sum()))
    check("cohort size", result["cohort"]["rows"] == 136 and result["cohort"]["species"] == 39
          and result["cohort"]["forests"] == 11 and result["cohort"]["captures"] == 6319)
    pair = original.merge(rebuilt, on=keys, suffixes=("_frozen", "_db"), validate="one_to_one")
    for col in ["AR", "PF", "analysis_mass_g", "profile", "alternative", "neighborhood"]:
        compare("cohort " + col, pair[col + "_frozen"], pair[col + "_db"])
    for col in ["genus", "family", "phyllostomidae"]:
        check("cohort " + col, pair[col + "_frozen"].equals(pair[col + "_db"]))
    vmatch = oldsites.merge(sites, on="forest", validate="one_to_one")
    for col in ["profile", "alternative", "neighborhood"]:
        compare("all archived site " + col, vmatch[col], vmatch["gedi12km_" + col])

    # Independent arithmetic recreates the main model's standardized design and capped outcome.
    for label, col in [("mass", "analysis_mass_g"), ("AR", "AR"), ("PF", "PF")]:
        vec = np.log(rebuilt.drop_duplicates("species")[col])
        rebuilt["zlog_" + label + "_species"] = (np.log(rebuilt[col]) - vec.mean()) / vec.std(ddof=0)
    u = rebuilt.drop_duplicates("forest").profile
    rebuilt["zU_forests"] = (rebuilt.profile - u.mean()) / u.std(ddof=0)
    for label in ["mass", "AR", "PF"]:
        rebuilt["fixed_log_" + label] = rebuilt["zlog_" + label + "_species"]
        rebuilt["fixed_log_" + label + "_x_U"] = rebuilt["fixed_log_" + label] * rebuilt.zU_forests
    for cap, name in [(30, "primary"), (None, "uncapped")]:
        n = rebuilt.high + rebuilt.low
        neff = np.minimum(n, cap) if cap else n
        ha, la = neff * rebuilt.high / n + .5, neff * rebuilt.low / n + .5
        computed = rebuilt.assign(response_y=np.log(ha / la) - np.log(rebuilt.effort_ratio),
                                  sampling_variance=1 / ha + 1 / la)
        archived = pd.read_csv(frozen / ("outputs/" + name + "_model_rows.csv"))
        cmp = archived.merge(computed, on=keys, suffixes=("_frozen", "_db"), validate="one_to_one")
        for col in ["response_y", "sampling_variance"] + ["fixed_log_" + k + suffix for suffix in ["", "_x_U"] for k in ["mass", "AR", "PF"]]:
            compare(name + " model " + col, cmp[col + "_frozen"], cmp[col + "_db"])
        if cap:
            rebuilt["response_y_cap30"] = computed.response_y
            rebuilt["sampling_variance_cap30"] = computed.sampling_variance
        else:
            compare("DB stored log odds are uncapped", computed.response_y, computed.logodds_upper)
            compare("DB stored variance is uncapped", computed.sampling_variance, computed.logodds_var)
    result["count_cap"] = dict(primary=30, db_stored=None, n_rows_above_cap=int((rebuilt.records > 30).sum()),
                               max_response_change=float(np.max(np.abs(rebuilt.response_y_cap30 - rebuilt.logodds_upper))),
                               max_variance_change=float(np.max(np.abs(rebuilt.sampling_variance_cap30 - rebuilt.logodds_var))))

    # Show what a silent substitution of primary DB values would change.
    primary_all = counts.merge(sites[["forest", "gedi12km_profile"]], on="forest", validate="many_to_one")
    primary_all = primary_all.merge(species[["species", "aspect_ratio", "peak_frequency", "body_mass"]], on="species", validate="many_to_one")
    primary_selected = primary_all[(primary_all.method == "capture") & primary_all.tree_match & (primary_all.records >= 5)
                                  & primary_all.gedi12km_profile.notna()
                                  & (primary_all[["aspect_ratio", "peak_frequency", "body_mass"]] > 0).all(axis=1)]
    added = sorted(set(primary_selected.species) - set(roster.species))
    additional = primary_selected[primary_selected.species.isin(added)].groupby("species").agg(rows=("species", "size"), captures=("records", "sum")).reset_index()
    additional = additional.merge(primary[(primary.trait == "body_mass")][["species", "value", "source_id"]], on="species", validate="one_to_one")
    result["default_primary_substitution"] = dict(rows=len(primary_selected), species=int(primary_selected.species.nunique()),
                                                   forests=int(primary_selected.forest.nunique()), captures=int(primary_selected.records.sum()),
                                                   added_species=additional.to_dict("records"), performed=False)
    primroster = roster.merge(species[["species", "aspect_ratio", "peak_frequency", "body_mass", "diet_plant"]], on="species", validate="one_to_one")
    for old, new in [("AR", "aspect_ratio"), ("PF", "peak_frequency"), ("analysis_mass_g", "body_mass")]:
        compare("DB primary values for existing cohort " + old, primroster[old], primroster[new])
    result["diet"] = dict(db_has_det_fruit=False, db_traits=sorted(set(traits.loc[traits.trait.str.startswith("diet_"), "trait"])),
                           frozen_fruit_species=int(roster.fruit_majority.sum()), frozen_fruit_rows=int(original.fruit_majority.sum()),
                           primary_plant_majority_species=int((primroster.diet_plant > 50).sum()),
                           incorrectly_added_if_plant_equals_fruit=primroster[(primroster.diet_plant > 50) & ~primroster.fruit_majority]
                           [["species", "det_fruit", "diet_plant"]].replace({np.nan: None}).to_dict("records"),
                           conclusion="Retain archived COMBINE det_fruit for fruit-majority sensitivity; diet_plant is not interchangeable.")
    conflicts = pd.read_csv(db / "trait_conflicts.csv")
    conflicts = conflicts[conflicts.species.isin(roster.species) & conflicts.trait.isin(["aspect_ratio", "peak_frequency", "body_mass"])]
    conflict_values = traits.merge(conflicts[["species", "trait"]], on=["species", "trait"], validate="many_to_one")
    result["cohort_trait_conflicts"] = dict(n_species_trait_combinations=len(conflicts), selected=json.loads(conflicts.to_json(orient="records", double_precision=15)),
                                           all_source_values=json.loads(conflict_values.to_json(orient="records", double_precision=15)))

    # The age summary has the same source but cannot reconstruct the original Brownian kernel.
    agepath = repo / sources.loc["node_ages", "path"]
    check("node ages source hash", sha256(agepath.read_bytes()).hexdigest() == lock["sources"]["phylogeny"]["sha256"]
          == sources.loc["node_ages", "sha256"])
    with np.load(agepath, allow_pickle=False) as z:
        names, ages = z["names"].astype(str), z["ages_ma"]
        lookup = {name: i for i, name in enumerate(names)}
        phy = pd.read_csv(db / "phylo_pairs.csv")
        phy = phy[(phy.tree_set == "tree126") & phy.species_a.isin(roster.species) & phy.species_b.isin(roster.species)]
        check("all cohort phylogenetic pairs", len(phy) == 39 * 38 // 2, n=len(phy))
        draws = ages[:, phy.species_a.map(lookup).to_numpy(), phy.species_b.map(lookup).to_numpy()]
        for q, col in [(.5, "age_median_ma"), (.025, "age_q025_ma"), (.975, "age_q975_ma")]:
            compare("DB pair summary " + col, np.quantile(draws, q, axis=0), phy[col])
    result["phylogeny"] = dict(source_node_ages_sha256=sources.loc["node_ages", "sha256"], cohort_pairs=len(phy),
                                full_kernel_recoverable_from_db_alone=False,
                                reason="DB retains pairwise median and interval, not 20 per-tree age matrices and tree maxima required for mean_tree(1 - ages/tree_max).",
                                exact_source_available_in_repository=True)
    for dbname, oldname in [("field_inventory", "field_inventory"), ("conenna_traits", "reported_traits"), ("vegetation_sites", "vegetation")]:
        check("shared source hash " + dbname, sources.loc[dbname, "sha256"] == lock["sources"][oldname]["sha256"])
    check("trait audit excludes no existing frozen species", set(roster.species) == set(rebuilt.species))
    result["n_checks"] = len(result["checks"])
    result["all_checks_passed"] = all(item["passed"] for item in result["checks"])
    result["decision"] = "No material change to frozen 39-species primary model inputs. Replay uses source-specific roster and raw-count cap; exact K comes from the pinned repository NPZ. COMBINE fruit source is required for the fruit-only sensitivity and is not present in this DB."
    if not result["all_checks_passed"]:
        result["status"] = "FAIL"
    rebuilt.to_csv(out / "db_reconstructed_capture_inputs.csv", index=False, float_format="%.17g")
    additional.to_csv(out / "added_species_if_primary_defaults.csv", index=False)
    conflict_values.to_csv(out / "cohort_conflicting_trait_values.csv", index=False)
    (out / "capture_db_audit.json").write_text(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    print(json.dumps({k: result[k] for k in ["status", "n_checks", "all_checks_passed", "cohort", "count_cap"]}))
    assert result["all_checks_passed"]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("db_dir", type=Path)
    ap.add_argument("repo_dir", type=Path)
    ap.add_argument("output_dir", type=Path)
    args = ap.parse_args()
    audit(args.db_dir, args.repo_dir, args.output_dir)

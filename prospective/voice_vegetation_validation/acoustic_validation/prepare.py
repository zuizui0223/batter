"""Freeze source-explicit acoustic inputs before any acoustic outcome fit.

Selection depends on recorded totals, input availability and source identity;
neither the upper/lower response nor its association with vegetation is fitted.
"""
from pathlib import Path
from hashlib import sha256
import io
import json
import zipfile

import numpy as np
import pandas as pd
from scipy.linalg import block_diag, helmert

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PARENT = HERE.parent
LAYER = ROOT / "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer"
FILES = {
    "joined_acoustic": PARENT / "outputs/acoustic_records_with_profiles.csv",
    "site_profiles": PARENT / "outputs/acoustic_site_profiles.csv",
    "site_metadata": PARENT / "acoustic_site_metadata.csv",
    "broad_traits": LAYER.parent / "traits.csv",
    "conenna_traits": PARENT / "inputs/conenna_reported_traits.csv",
    "node_ages": LAYER / "node_ages.npz",
    "capture_panel": PARENT / "capture_reproduction/inputs/capture_panel.csv",
    "capture_scaling": PARENT / "capture_reproduction/inputs/source_lock.json",
    "capture_fits": PARENT / "capture_reproduction/outputs/observed_fits.json",
    "database_archive": PARENT / "database_replay/inputs/batter_vertical_db_v1.zip",
}
REGION = {"Aargau": "Europe", "Bavarian": "Europe", "Amana": "Neotropics",
          "BDFFP": "Neotropics", "Nouragues": "Neotropics", "Apennines": "Europe",
          "Belarus_E1": "Europe", "Thayatal": "Europe", "Greensboro": "North_America"}
TRAITS = ["zlog_mass_species", "zlog_AR_species", "zlog_PF_species"]


def write_csv(frame, path):
    frame.to_csv(path, index=False, float_format="%.17g", lineterminator="\n")


def design_audit(panel):
    """Use predictors alone to assess estimability after forest intercepts."""
    x = panel.sort_values(["forest", "condition", "species"])
    group_sizes = x.groupby(["forest", "condition"], sort=True).size()
    blocks = [helmert(n, full=False) if n > 1 else np.zeros((0, 1)) for n in group_sizes]
    H = block_diag(*blocks)
    T = x[TRAITS].to_numpy()
    main = H @ np.column_stack([T, T * x.zU_forests.to_numpy()[:, None]])
    extra = H @ (T * x.region.eq("Europe").to_numpy()[:, None])
    result = {}
    for label, matrix in [("primary", main), ("region_adjusted", np.column_stack([main, extra]))]:
        singular = np.linalg.svd(matrix, compute_uv=False)
        result[label] = {"columns": matrix.shape[1], "rank": int(np.linalg.matrix_rank(matrix)),
                         "contrast_rows": matrix.shape[0], "residual_dimension": matrix.shape[0] - matrix.shape[1],
                         "condition_number": float(singular[0] / singular[-1])}
    return result


def main():
    out = HERE / "inputs"
    out.mkdir(parents=True, exist_ok=True)
    source_hashes = {k: {"path": str(p.relative_to(ROOT)), "sha256": sha256(p.read_bytes()).hexdigest()}
                     for k, p in FILES.items()}
    # Check the pre-existing acoustic join against its recorded manifest.
    manifest = json.loads((PARENT / "outputs/manifest.json").read_text())
    expected = manifest.get("files", manifest.get("outputs", {}))
    for label in ("joined_acoustic", "site_profiles"):
        path = FILES[label]
        expected_hash = expected.get(str(path.relative_to(ROOT)))
        if expected_hash is None:
            expected_hash = expected.get(path.name)
        if isinstance(expected_hash, dict):
            expected_hash = expected_hash.get("sha256")
        if expected_hash is not None:
            assert source_hashes[label]["sha256"] == expected_hash

    raw = pd.read_csv(FILES["joined_acoustic"])
    assert len(raw) == 108 and not raw.duplicated(["forest", "condition", "species"]).any()
    np.testing.assert_array_equal(raw.low + raw.high, raw.records)
    raw.insert(0, "acoustic_source_row", np.arange(len(raw)))
    raw["region"] = raw.forest.map(REGION)
    assert raw.region.notna().all()
    conenna = raw.region.eq("Neotropics")
    europe = raw.region.eq("Europe")
    raw["AR"] = np.where(conenna, raw.reported_aspect_ratio,
                         np.where(europe, raw.archived_acoustic_physical_aspect_ratio, np.nan))
    raw["PF"] = np.where(conenna, raw.peak_frequency_khz,
                         np.where(europe, raw.archived_acoustic_peak_frequency_khz, np.nan))
    raw["trait_pair_source"] = np.where(conenna, "conenna_traits",
                                       np.where(europe, "archived_broad_traits", "not_in_fixed_source_scope"))
    raw["analysis_mass_g"] = raw.archived_acoustic_analysis_mass_g
    raw["mass_source"] = "archived_analysis_mass_g"
    # Independent joins back to the source trait tables guard column provenance.
    bt = pd.read_csv(FILES["broad_traits"]).set_index("species")
    ct = pd.read_csv(FILES["conenna_traits"]).set_index("species")
    assert bt.index.is_unique and ct.index.is_unique
    for mask, column, source, source_column in [(conenna, "AR", ct, "aspect.ratio"),
                                               (conenna, "PF", ct, "peak.f"),
                                               (europe, "AR", bt, "AR"), (europe, "PF", bt, "PF")]:
        np.testing.assert_allclose(raw.loc[mask, column], raw.loc[mask, "species"].map(source[source_column]),
                                   rtol=0, atol=1e-8, equal_nan=True)
    np.testing.assert_allclose(raw.analysis_mass_g, raw.species.map(bt.analysis_mass_g), rtol=0, atol=1e-8, equal_nan=True)
    # Restore source precision for these traits, preserving the source rule.
    raw.loc[conenna, "AR"] = raw.loc[conenna, "species"].map(ct["aspect.ratio"])
    raw.loc[conenna, "PF"] = raw.loc[conenna, "species"].map(ct["peak.f"])
    raw.loc[europe, "AR"] = raw.loc[europe, "species"].map(bt.AR)
    raw.loc[europe, "PF"] = raw.loc[europe, "species"].map(bt.PF)
    raw["analysis_mass_g"] = raw.species.map(bt.analysis_mass_g)

    with np.load(FILES["node_ages"], allow_pickle=False) as z:
        names = z["names"].astype(str)
        assert z["ages_ma"].shape == (20, 126, 126)
    tips = {name: i for i, name in enumerate(names)}
    raw["tip"] = raw.species.map(tips)
    upper = raw[["pavd_15_20_m", "pavd_20_25_m"]].mean(axis=1, skipna=False)
    lower = raw[["pavd_0_5_m", "pavd_5_10_m"]].mean(axis=1, skipna=False)
    raw["U"] = (upper - lower) / (upper + lower)
    raw["has_profile"] = raw.profile_status.eq("EXACT_CONTAINING_CELL_AT_DOCUMENTED_COORDINATE") & raw.U.notna()
    raw["has_pair_traits"] = raw.AR.gt(0) & raw.PF.gt(0)
    raw["has_mass"] = raw.analysis_mass_g.gt(0)
    raw["has_tree"] = raw.tip.notna()
    raw["positive_total"] = raw.records.gt(0)
    raw["at_least_five"] = raw.records.ge(5)
    raw["selected"] = raw[["has_profile", "has_pair_traits", "has_mass", "has_tree", "at_least_five"]].all(axis=1)
    write_csv(raw, out / "selection_audit.csv")
    panel = raw.loc[raw.selected].copy().sort_values(["forest", "condition", "species"]).reset_index(drop=True)
    assert len(panel) == 36 and panel.species.nunique() == 21 and panel.forest.nunique() == 5
    assert panel.groupby("forest").size().to_dict() == {"Aargau": 8, "Amana": 11, "BDFFP": 6, "Bavarian": 6, "Nouragues": 5}
    assert panel.tree_match.all()
    with zipfile.ZipFile(FILES["database_archive"]) as z:
        families = pd.read_csv(io.BytesIO(z.read("species.csv"))).set_index("species").family
    panel["family"] = panel.species.map(families)
    assert panel.family.notna().all()
    panel["genus"] = panel.species.str.split("_").str[0]
    scale = {}
    for label, column in (("mass", "analysis_mass_g"), ("AR", "AR"), ("PF", "PF")):
        values = np.log(panel.drop_duplicates("species")[column])
        mean, sd = float(values.mean()), float(values.std(ddof=0))
        panel[f"zlog_{label}_species"] = (np.log(panel[column]) - mean) / sd
        scale[label] = {"mean_log": mean, "sd_log": sd, "n_species": 21, "ddof": 0}
    values = panel.drop_duplicates("forest").U
    mean, sd = float(values.mean()), float(values.std(ddof=0))
    panel["zU_forests"] = (panel.U - mean) / sd
    scale["U"] = {"mean": mean, "sd": sd, "n_forests": 5, "ddof": 0}
    keep = ["acoustic_source_row", "forest", "method", "condition", "region", "species", "genus", "family", "tip",
            "low", "high", "records", "effort_ratio", "AR", "PF", "analysis_mass_g", "trait_pair_source", "mass_source",
            "U", "zU_forests", *TRAITS, "lower_height_m", "upper_height_m", "upper_canopy_position", "coordinate_grain"]
    panel = panel[keep]
    write_csv(panel, out / "panel.csv")
    species = panel.drop_duplicates("species").sort_values("species")
    write_csv(species[["species", "region", "genus", "family", "tip", "AR", "PF", "analysis_mass_g",
                       "trait_pair_source", "mass_source", *TRAITS]], out / "species.csv")
    sites = panel.groupby("forest", sort=True).agg(region=("region", "first"), species=("species", "nunique"),
          rows=("species", "size"), U=("U", "first"), zU_forests=("zU_forests", "first"),
          effort_ratio=("effort_ratio", "first"), lower_height_m=("lower_height_m", "first"),
          upper_height_m=("upper_height_m", "first"), upper_canopy_position=("upper_canopy_position", "first"),
          coordinate_grain=("coordinate_grain", "first")).reset_index()
    write_csv(sites, out / "sites.csv")
    designs = {"full": design_audit(panel)}
    for forest in sorted(panel.forest.unique()):
        designs["omit_" + forest] = design_audit(panel[panel.forest.ne(forest)])
    designs["new_forests_only"] = design_audit(panel[~panel.forest.isin(["Amana", "BDFFP"])])
    assert all(d["primary"]["rank"] == 6 and d["region_adjusted"]["rank"] == 9 for d in designs.values())
    capture = pd.read_csv(FILES["capture_panel"])
    matched = capture[capture.species.isin(species.species)]
    # Independent pre-fit finding: fully adjusted matched-taxon capture target
    # is not estimable. Do not simplify the model after seeing its outcome.
    sorted_match = matched.sort_values(["forest", "condition", "species"])
    ns = sorted_match.groupby(["forest", "condition"], sort=True).size()
    H = block_diag(*[helmert(n, full=False) if n > 1 else np.zeros((0, 1)) for n in ns])
    T = sorted_match[TRAITS].to_numpy()
    X = H @ np.column_stack([T, T * sorted_match.zU_forests.to_numpy()[:, None]])
    _, singular, vh = np.linalg.svd(X)
    assert np.linalg.matrix_rank(X) == 5 and abs(vh[-1, 5]) > .1
    capture_scale = json.loads(FILES["capture_scaling"].read_text())["standardization"]
    factor = scale["PF"]["sd_log"] * scale["U"]["sd"] / (capture_scale["PF"]["sd_log"] * capture_scale["profile"]["sd"])
    lock = {"status": "INPUTS_AND_DESIGNS_PREPARED_BEFORE_ACOUSTIC_OUTCOME_FIT", "sources": source_hashes,
            "selection": "records>=5, positive source-paired AR/PF and original mass, exact tree126, fixed archived profile",
            "source_rule": "Europe: archived broad AR/PF pair; Neotropics: Conenna AR/PF pair; original analysis_mass_g everywhere",
            "standardization": scale, "designs": designs,
            "cohort": {"rows": 36, "species": 21, "forests": 5, "regions": 2,
                       "species_by_region": species.region.value_counts().to_dict(), "families": species.family.value_counts().to_dict()},
            "capture_comparison": {"same_species": int(matched.species.nunique()), "rows": len(matched),
                                   "forests": int(matched.forest.nunique()), "matched_fixed_rank": 5,
                                   "target_nullvector_component": float(vh[-1, 5]),
                                   "matched_capture_fit_planned": False,
                                   "reason": "The six-term matched-taxon target is not identifiable before fitting.",
                                   "capture_beta_to_acoustic_unit_factor": factor},
            "permutation": {"unit": "forest U within region", "assignments": 12, "includes_identity": True,
                            "minimum_enumerated_p": 1/12, "one_sided_direction": "negative", "plus_one_adjustment": False},
            "outcome_models_fitted": False}
    (HERE / "source_lock.json").write_text(json.dumps(lock, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    print(json.dumps({"cohort": lock["cohort"], "design": designs["full"], "outcome_models_fitted": False}))


if __name__ == "__main__":
    main()

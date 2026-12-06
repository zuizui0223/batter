"""Reconstruct the capture cohort from pinned repository inputs, without fitting.

Run from any directory: python path/to/capture_reproduction/prepare.py
"""
from hashlib import sha256
from pathlib import Path
import json

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MANUSCRIPT = ROOT / "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript"
LAYER = MANUSCRIPT / "all_pair_layer_transfer"
SOURCES = {
    "field_inventory": (LAYER / "field_inventory.csv", "43bd15050d647082e334a8d8095cb8605c661039dd55d121ecc283abc5ea8971"),
    "reported_traits": (HERE.parent / "inputs/conenna_reported_traits.csv", "1575547db41279b367dd686db287265c24968627a15dddd4cf7ea1ca87b95159"),
    "mass_diet": (MANUSCRIPT / "traits.csv", "6876185cd6d3b06613bef0fbfa6eebc2b8e1c03d79559800ca6d50388a8a01a7"),
    "phylogeny": (LAYER / "node_ages.npz", "0081a5948191e33b3f9914f4dbe2934d1affa76861962bf3a4d459abc88830e1"),
    "vegetation": (HERE / "inputs/vegetation_sites.csv", "0820f2af99f0a5845234e5a929413745f85759dd85b4842b019888b9886f6399"),
    "family": (MANUSCRIPT / "plant_wing_height/capture_inventory.csv", "68211cae0a549f5420ad2f2d5f58db25d6dfa2e03e398420cdba1d8eee879b95"),
}
def write_csv(table, path):
    table.to_csv(path, index=False, float_format="%.17g", lineterminator="\n")


def load_kernel():
    with np.load(SOURCES["phylogeny"][0], allow_pickle=False) as d:
        ages = d["ages_ma"]
        names = d["names"].astype(str)
        K = (1 - ages / ages.max(axis=(1, 2), keepdims=True)).mean(axis=0)
    assert np.allclose(K, K.T) and np.allclose(np.diag(K), 1)
    assert np.linalg.eigvalsh(K).min() > -1e-9
    return names, K


def prepare():
    inputs = HERE / "inputs"
    inputs.mkdir(exist_ok=True)
    locks = {}
    for label, (path, expected) in SOURCES.items():
        actual = sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Changed source {label}: {actual} != {expected}")
        locks[label] = {"path": str(path.relative_to(ROOT)), "sha256": actual}

    raw = pd.read_csv(SOURCES["field_inventory"][0])
    raw.insert(0, "source_row", np.arange(len(raw)))
    assert not raw.duplicated(["forest", "method", "condition", "species"]).any()
    assert np.allclose(raw.records, raw.low + raw.high, equal_nan=True)
    reported = pd.read_csv(SOURCES["reported_traits"][0])[
        ["species", "aspect.ratio", "peak.f"]
    ].rename(columns={"aspect.ratio": "AR", "peak.f": "PF"})
    traits = pd.read_csv(SOURCES["mass_diet"][0])[
        ["species", "adult_mass_g", "analysis_mass_g", "det_fruit", "det_nect", "det_inv"]
    ]
    sites = pd.read_csv(SOURCES["vegetation"][0])
    taxonomy = pd.read_csv(SOURCES["family"][0])[["species", "family"]].drop_duplicates()
    assert not taxonomy.species.duplicated().any()
    names, _ = load_kernel()
    tip = {name: i for i, name in enumerate(names)}
    base = raw.loc[
        raw.method.eq("capture") & raw.tree_match.eq(True) & raw.records.ge(5)
        & raw.forest.isin(sites.loc[sites.profile.notna(), "forest"])
    ].copy()
    audit = base.merge(reported, how="left", on="species", validate="many_to_one")
    audit = audit.merge(traits, how="left", on="species", validate="many_to_one")
    audit["has_AR"] = audit.AR.gt(0)
    audit["has_PF"] = audit.PF.gt(0)
    audit["has_mass"] = audit.analysis_mass_g.gt(0)
    audit["selected"] = audit.has_AR & audit.has_PF & audit.has_mass
    write_csv(audit, inputs / "selection_audit.csv")
    panel = audit.loc[audit.selected].copy()
    panel = panel.merge(sites[["forest", "profile", "alternative", "neighborhood"]], on="forest", validate="many_to_one")
    panel = panel.merge(taxonomy, how="left", on="species", validate="many_to_one")
    panel = panel.sort_values("source_row").reset_index(drop=True)
    assert np.isfinite(panel[["records", "low", "high", "effort_ratio"]]).all().all()
    panel["tip"] = panel.species.map(tip)
    panel["genus"] = panel.species.str.split("_").str[0]
    panel["phyllostomidae"] = panel.family.eq("Phyllostomidae")
    # Missing diet remains missing in the source column; it is not imputed zero.
    panel["fruit_majority"] = panel.det_fruit.gt(50)
    assert panel.family.notna().all() and panel.tip.notna().all()
    assert len(panel) == 136 and panel.species.nunique() == 39 and panel.forest.nunique() == 11
    assert panel[["forest", "condition"]].drop_duplicates().shape[0] == 12
    assert panel.records.sum() == 6319
    assert np.array_equal(panel.analysis_mass_g, panel.adult_mass_g)
    scale = {}
    for label, col in [("mass", "analysis_mass_g"), ("AR", "AR"), ("PF", "PF")]:
        values = np.log(panel.drop_duplicates("species")[col])
        mean, sd = float(values.mean()), float(values.std(ddof=0))
        panel[f"log_{label}"] = np.log(panel[col])
        panel[f"zlog_{label}_species"] = (panel[f"log_{label}"] - mean) / sd
        scale[label] = {"mean_log": mean, "sd_log": sd, "ddof": 0, "n_species": 39}
    for col in ("profile", "alternative", "neighborhood"):
        values = panel.drop_duplicates("forest")[col]
        mean, sd = float(values.mean()), float(values.std(ddof=0))
        panel[f"z_{col}"] = (panel[col] - mean) / sd
        scale[col] = {"mean": mean, "sd": sd, "ddof": 0, "n_forests": 11}
    panel["U"] = panel.profile
    panel["zU_forests"] = panel.z_profile
    species = panel.drop_duplicates("species").sort_values("species")
    correlation = float(species[["log_AR", "log_PF"]].corr().iloc[0, 1])
    assert abs(correlation + 0.7524378578097847) < 1e-12
    write_csv(panel, inputs / "capture_panel.csv")
    roster = species[["species", "genus", "family", "tip", "AR", "PF", "analysis_mass_g", "det_fruit", "phyllostomidae", "fruit_majority"]].copy()
    for label in ("mass", "AR", "PF"):
        roster[f"zlog_{label}_species"] = species[f"zlog_{label}_species"]
    write_csv(roster, inputs / "species_roster.csv")
    write_csv(panel.groupby(["forest", "condition"], sort=True).agg(
        species=("species", "nunique"), records=("records", "sum"),
        low=("low", "sum"), high=("high", "sum"),
        effort_ratio=("effort_ratio", "first"), U=("U", "first")
    ).reset_index(), inputs / "forest_panels.csv")
    genus = panel.groupby("genus").agg(species=("species", "nunique"), forests=("forest", "nunique"), rows=("species", "size")).reset_index()
    genus["reported_eight_compatible"] = genus.species.ge(2) & genus.forests.ge(2)
    write_csv(genus, inputs / "genera.csv")
    result = {
        "status": "INPUTS_RECONSTRUCTED_BEFORE_OUTCOME_MODEL",
        "source_base_commit": "3ed02c8ed4ac26288bcd3f43335f7eebc6335292",
        "vegetation_source_commit": "bbf15da59772392fec4b9e4faf9153cabc586ff4",
        "vegetation_source_path": "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/pair_rank/vegetation/sites.csv",
        "sources": locks,
        "selection": "capture & tree_match & records>=5 & saved GEDI & positive reported AR/PF & positive analysis_mass_g",
        "n_rows": len(panel), "n_species": 39, "n_forests": 11, "n_panels": 12, "captures": 6319,
        "log_AR_log_PF_correlation": correlation,
        "standardization": scale,
        "subsets": {
            "phyllostomidae": {"definition": "family == Phyllostomidae, PHYLACINE family retained in capture_inventory", "species": int(roster.phyllostomidae.sum()), "rows": int(panel.phyllostomidae.sum())},
            "fruit_majority": {"definition": "COMBINE det_fruit > 50; original cutoff unknown", "species": int(roster.fruit_majority.sum()), "rows": int(panel.fruit_majority.sum())},
        },
        "limitations": ["Original executable model not recovered", "Original count cap, covariance specification and permutation settings unknown", "Eight genus eligibility and fruit cutoff are explicit reconstruction choices"],
    }
    (inputs / "source_lock.json").write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps({key: result[key] for key in ("n_rows", "n_species", "n_forests", "n_panels", "captures", "log_AR_log_PF_correlation")}))
    return panel


if __name__ == "__main__":
    prepare()

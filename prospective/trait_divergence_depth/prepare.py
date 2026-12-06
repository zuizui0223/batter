"""Lock observed inputs and coverage without calculating trait-depth statistics."""
from pathlib import Path
from hashlib import sha256
import json
import subprocess
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MAN = ROOT / "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript"
SOURCES = {
    "field": MAN / "all_pair_layer_transfer/field_inventory.csv",
    "ages": MAN / "all_pair_layer_transfer/node_ages.npz",
    "paths": ROOT / "prospective/age_vertical_separation/tree_paths.npz",
    "reported": ROOT / "prospective/voice_vegetation_validation/inputs/conenna_reported_traits.csv",
    "mass_diet": MAN / "traits.csv",
    "taxonomy": MAN / "plant_wing_height/capture_inventory.csv",
    "taxonomy_southern": MAN / "plant_wing_height/southern_inventory.csv",
    "taxonomy_sisters": ROOT / "prospective/macro_community_fd/wing_call_transfer/sister_species_layers/sisters.csv",
}


def prepare():
    dest = HERE / "inputs"
    dest.mkdir(parents=True, exist_ok=True)
    raw = pd.read_csv(SOURCES["field"])
    raw.insert(0, "source_row", np.arange(len(raw)))
    assert not raw.duplicated(["forest", "method", "condition", "species"]).any()
    np.testing.assert_allclose(raw.low + raw.high, raw.records)
    reported = pd.read_csv(SOURCES["reported"]).rename(
        columns={"aspect.ratio": "AR", "peak.f": "PF"})
    assert reported.species.is_unique
    aux = pd.read_csv(SOURCES["mass_diet"])[["species", "analysis_mass_g", "det_fruit"]]
    tax = pd.concat([pd.read_csv(SOURCES[k])[["species", "family"]]
                     for k in ("taxonomy", "taxonomy_southern")]).dropna().drop_duplicates()
    sisters = pd.read_csv(SOURCES["taxonomy_sisters"])
    tax = pd.concat([tax, *[sisters[[k, "family"]].rename(columns={k: "species"})
                           for k in ("a", "b")]]).dropna().drop_duplicates()
    assert aux.species.is_unique and tax.species.is_unique
    tax["genus"] = tax.species.str.split("_").str[0]
    genus_tax = tax[["genus", "family"]].drop_duplicates()
    assert genus_tax.genus.is_unique
    eligible = raw.loc[(raw.method == "capture") & raw.tree_match & (raw.records >= 5)
                       & (raw.forest != "PedrasGrandes")].copy()
    audit = eligible.merge(reported, on="species", how="left", validate="many_to_one")
    audit["complete_reported_AR_PF"] = audit.AR.gt(0) & audit.PF.gt(0)
    audit.to_csv(dest / "selection_audit.csv", index=False)
    panel = audit.loc[audit.complete_reported_AR_PF].copy()
    panel["panel"] = panel.forest + "@" + panel.condition
    # Connectivity is a support check, using species identities and panels only.
    vertices = {("s", s) for s in panel.species} | {("p", p) for p in panel.panel}
    graph = {v: set() for v in vertices}
    for r in panel.itertuples():
        a, b = ("s", r.species), ("p", r.panel)
        graph[a].add(b); graph[b].add(a)
    remaining = set(vertices); components = []
    while remaining:
        frontier = [min(remaining)]; seen = set(frontier)
        while frontier:
            node = frontier.pop()
            for neighbor in graph[node] - seen:
                seen.add(neighbor); frontier.append(neighbor)
        components.append(seen); remaining -= seen
    components.sort(key=lambda c: (-sum(a == "s" for a, _ in c), sorted(c)))
    selected_species = {b for a, b in components[0] if a == "s"}
    panel = panel[panel.species.isin(selected_species)].sort_values("source_row")
    roster = panel.drop_duplicates("species")[["species", "AR", "PF", "aspect.ratio_ref", "peak.f_ref"]]
    roster = roster.merge(aux, on="species", how="left", validate="one_to_one")
    roster = roster.merge(tax[["species", "family"]], on="species", how="left", validate="one_to_one")
    roster["genus"] = roster.species.str.split("_").str[0]
    roster["family_resolution"] = np.where(roster.family.notna(), "exact_species", "unambiguous_genus")
    roster["family"] = roster.family.fillna(roster.genus.map(genus_tax.set_index("genus").family))
    roster["n_forests"] = roster.species.map(panel.groupby("species").forest.nunique())
    roster["fruit_majority"] = np.where(roster.det_fruit.isna(), np.nan,
                                        (roster.det_fruit > 50).astype(float))
    roster = roster.sort_values("species").reset_index(drop=True)
    assert roster.family.notna().all()
    with np.load(SOURCES["ages"], allow_pickle=False) as tree:
        names = list(tree["names"])
        roster["tip"] = roster.species.map({s: i for i, s in enumerate(names)})
        assert roster.tip.notna().all()
        draws = tree["draw_indices"].astype(int).tolist()
    panel.to_csv(dest / "capture_panel.csv", index=False, float_format="%.17g")
    roster.to_csv(dest / "species_roster.csv", index=False, float_format="%.17g")
    summary = {
        "source_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "sources": {k: {"path": str(v.relative_to(ROOT)), "sha256": sha256(v.read_bytes()).hexdigest()}
                    for k, v in SOURCES.items()},
        "selection": "capture; tree_match; records>=5; exclude nonsynchronous PedrasGrandes; positive reported AR/PF; largest connected component",
        "rows": len(panel), "species": len(roster), "forests": panel.forest.nunique(),
        "panels": panel.panel.nunique(), "captures": float(panel.records.sum()),
        "components_before_restriction": len(components),
        "component_species_counts": [sum(a == "s" for a, _ in c) for c in components],
        "family_counts": roster.family.value_counts().to_dict(),
        "repeated_forest_species": int((roster.n_forests >= 2).sum()),
        "mass_complete_species": int(roster.analysis_mass_g.gt(0).sum()),
        "diet_complete_species": int(roster.fruit_majority.notna().sum()),
        "diet_state_counts": roster.fruit_majority.value_counts().to_dict(),
        "tree_draws": draws, "reference_tree": min(draws),
        "trait_standard_errors": "Not present in reported AR/PF table; zero-error baseline is an assumption, with declared error scenarios.",
        "status": "INPUT_COVERAGE_ONLY_NO_DEPTH_OUTCOME_COMPUTED",
    }
    (dest / "source_lock.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps({k: v for k, v in summary.items() if k != "sources"}, indent=2))


if __name__ == "__main__":
    prepare()

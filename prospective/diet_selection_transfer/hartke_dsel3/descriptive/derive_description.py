#!/usr/bin/env python3
"""Post-score descriptive summaries only; no model fitting or endpoint changes."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent.parent
INPUT = BASE / "dsel3_results"
OUT = Path(__file__).resolve().parent

profiles = pd.read_csv(INPUT / "context_profiles.tsv", sep="\t")
p = profiles.loc[profiles.setting.eq("primary")].copy()
p[["Class", "Order", "Family"]] = p.category.str.split("|", expand=True)

cm = p.groupby(["colony", "category", "Order", "Family"])[["d", "a"]].mean().reset_index()
gm = cm.groupby(["category", "Order", "Family"])[["d", "a"]].mean().reset_index()
order = p.groupby(["colony", "round", "Order"])[["d", "a"]].sum().reset_index()
cm.to_csv(OUT / "family_mean_by_colony.tsv", sep="\t", index=False)
gm.to_csv(OUT / "family_mean_three_colonies.tsv", sep="\t", index=False)
order.to_csv(OUT / "order_by_colony_round.tsv", sep="\t", index=False)

unmatched = []
for (colony, rnd), g in p.groupby(["colony", "round"]):
    unmatched.append({
        "colony": colony,
        "round": rnd,
        "diet_detection_mass_families_not_detected_in_contemporaneous_traps": float(g.loc[g.a.eq(0), "d"].sum()),
        "n_families_detected_in_diet": int(g.d.gt(0).sum()),
        "n_families_detected_in_traps": int(g.a.gt(0).sum()),
    })
pd.DataFrame(unmatched).to_csv(OUT / "unmatched_detection_mass.tsv", sep="\t", index=False)

turnover = []
for colony, g in p.groupby("colony"):
    d = g.pivot(index="round", columns="category", values="d").sort_index()
    a = g.pivot(index="round", columns="category", values="a").sort_index()
    assert d.index.equals(a.index) and d.columns.equals(a.columns)
    hd = 1 - np.sqrt(d.values[:-1] * d.values[1:]).sum(axis=1)
    ha = 1 - np.sqrt(a.values[:-1] * a.values[1:]).sum(axis=1)
    gap = 1 - np.sqrt(d.values * a.values).sum(axis=1)
    turnover.append({
        "colony": colony,
        "n_contexts": len(d),
        "n_adjacent_pairs": len(d) - 1,
        "mean_adjacent_diet_H2": float(hd.mean()),
        "mean_adjacent_trap_H2": float(ha.mean()),
        "mean_same_round_diet_trap_H2": float(gap.mean()),
    })
pd.DataFrame(turnover).to_csv(OUT / "temporal_description.tsv", sep="\t", index=False)

scores = pd.read_csv(INPUT / "colony_scores.tsv", sep="\t")
wide = scores.pivot(index=["setting", "colony"], columns="model", values="H2")
comparison = pd.DataFrame({
    "S_vs_H_error_reduction_percent": 100 * (wide.H - wide.S) / wide.H,
    "S_vs_S0_error_reduction_percent": 100 * (wide.S0 - wide.S) / wide.S0,
    "H_vs_P_error_reduction_percent": 100 * (wide.P - wide.H) / wide.P,
}).reset_index()
comparison.to_csv(OUT / "colony_model_comparisons.tsv", sep="\t", index=False)

receipt = {
    "status": "POST_SCORE_DESCRIPTIVE_ONLY",
    "no_new_model_fit": True,
    "no_endpoint_replacement": True,
    "no_inferential_test": True,
    "profile_scope": "Primary full-night EP contexts: BE2-6, FL2-7, NP2-7; 17 contexts, 3 colonies.",
    "family_mean_weights": "Equal rounds within colony, then equal colonies for the three-colony mean; not pooled detections across colonies.",
    "unit": "Relative arthropod taxon-detection composition; not abundance, biomass, consumed mass, or fraction of individuals.",
    "unmatched_definition": "Sum of d for family categories with a exactly zero in the same colony/round. Trap nondetection is not biological absence.",
    "category_display_rule": "Sort descriptive family means by observed diet d; top family display is for explanation only, after scores.",
    "input_sha256": {name: hashlib.sha256((INPUT / name).read_bytes()).hexdigest() for name in ["context_profiles.tsv", "colony_scores.tsv"]},
}
(OUT / "descriptive_receipt.json").write_text(json.dumps(receipt, indent=2, ensure_ascii=False) + "\n")
print(json.dumps({"out_dir": str(OUT), "n_primary_contexts": len(unmatched), "n_family_keys": int(p.category.nunique())}))

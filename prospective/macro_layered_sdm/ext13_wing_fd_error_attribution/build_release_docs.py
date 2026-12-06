"""Write EXT13 report tables from immutable saved readouts; no new analysis."""
import json
from pathlib import Path

import pandas as pd


def table(headers, rows):
    return "\n".join(["| " + " | ".join(headers) + " |", "| " + " | ".join(["---"] * len(headers)) + " |"] + ["| " + " | ".join(map(str, row)) + " |" for row in rows])


def name(value):
    return str(value).strip().replace("_", " ").capitalize()


def main():
    base = Path(__file__).resolve().parent
    r = json.loads((base / "result.json").read_text())
    independent = json.loads((base / "independent_review.json").read_text())
    export = json.loads((base / "export_review.json").read_text())
    g = r["global"]
    regions = pd.read_csv(base / "region_global_decomposition.csv", float_precision="round_trip")
    points = pd.read_csv(base / "species_prediction_diagnostics.csv", float_precision="round_trip")
    pairs = pd.read_csv(base / "top5_pairs.csv", float_precision="round_trip")
    species = pd.read_csv(base / "top5_species.csv", float_precision="round_trip")
    groups = [("BF", "Different families"), ("BG", "Same family, different genera"), ("WG", "Same genus, distinct species")]
    component_rows = [[label, f"{g[c + '_mean_gain']:+.9f}", f"{g[c + '_covariance_gain']:+.9f}", f"{g[c + '_total_gain']:+.9f}"] for c, label in groups]
    mean_total = sum(g[c + "_mean_gain"] for c, _ in groups)
    covariance_total = sum(g[c + "_covariance_gain"] for c, _ in groups)
    component_rows.append(["All distinct pairs", f"{mean_total:+.9f}", f"{covariance_total:+.9f}", f"{g['total_gain']:+.9f}"])
    region_rows = []
    for row in regions.to_dict("records"):
        region_rows.append([row["scope"].replace("_", " ")] + [f"{row[c + '_total_gain']:+.9f}" for c, _ in groups] + [f"{row['total_gain']:+.9f}"])
    point_rows = []
    for scope in regions.scope:
        v = points.loc[points.scope.eq(scope)].set_index("model")
        point_rows.append([scope.replace("_", " "), f"{v.at['TAX', 'equal_active_species_MSE']:.9f}", f"{v.at['PHY', 'equal_active_species_MSE']:.9f}", f"{v.at['TAX', 'cell_point_MSE']:.9f}", f"{v.at['PHY', 'cell_point_MSE']:.9f}"])
    pair_rows = [[str(int(x["rank"])), f"*{name(x['species_a'])}* / *{name(x['species_b'])}*", x["pair_class"], f"{x['mean_gain']:+.9f}", f"{x['covariance_gain']:+.9f}", f"{x['total_gain']:+.9f}"] for x in pairs.loc[pairs.scope.eq("global")].to_dict("records")]
    species_rows = [[str(int(x["rank"])), f"*{name(x['species'])}*", f"{x['mean_gain']:+.9f}", f"{x['covariance_gain']:+.9f}", f"{x['total_gain']:+.9f}"] for x in species.loc[species.scope.eq("global")].to_dict("records")]
    report = f"""# B59-EXT13 — Fixed wing-diversity error attribution

Completed 2026-12-06 (Asia/Tokyo). **Descriptive attribution: COMPLETE; independent reconstruction and export checks: PASS. EXT12 broad-transfer adoption remains rejected.**

## 1. Result and retained interpretation

The previously observed TAX-to-PHY mean wing-diversity MSE reduction is reproduced exactly to numerical precision: **{g['TAX_squared_error']:.12f} to {g['PHY_squared_error']:.12f}, gain {g['total_gain']:+.12f} ({100 * g['total_gain'] / g['TAX_squared_error']:.6f}% relative)**. This is the completed EXT12 result, not a new accuracy result.

1. Under the fixed symmetric error-allocation rule, the positive net gain is assigned to **between-family pairs** (+0.253663609). The same-family/different-genus and same-genus components oppose it (−0.013595367 and −0.028152723).
2. The predicted-mean distance component contributes **{mean_total:+.9f}** globally; the conditional-covariance component contributes **{covariance_total:+.9f}**. The average improvement cannot be described as an across-the-board benefit from predictive uncertainty or improved resolution among close relatives.
3. Matching the geographic weights does not remove the trait-mean versus diversity ranking difference. Global point MSE still favors TAX (0.549754612 versus 0.580662625). PHY improves the point diagnostic in two windows under geographic weighting, versus one under the original equal-active-species weighting.

The retained statement concerns the geometry of **these saved predictions**: phylogeny changes the aggregate of species-pair distances in a way that improves final wing-Q error on average, with the positive allocation mainly at between-family resolution. This is compatible with worse point predictions for individual traits. It establishes neither a causal biological mechanism nor a general advantage for every geographic window or taxonomic class.

Source readouts: [result.json](ext13_wing_fd_error_attribution/result.json), [class decomposition](ext13_wing_fd_error_attribution/class_decomposition.csv), [point diagnostics](ext13_wing_fd_error_attribution/species_prediction_diagnostics.csv).

## 2. Fixed support and interpretation of the numbers

The analysis retains **7,976 primary cells, 243 active measured species, six geographic windows and 231 aligned 8 × 8 blocks**. The measured source has 264 species; inactive held species receive zero scoring weight. There are **7,002 region-specific co-mapped pair rows and 5,937 unique pairs**. These pair counts are bookkeeping support, not independent replicates.

The TAX model uses family/genus covariance structure; PHY uses the original phylogenetic covariance. EXT13 reads saved EXT12 predictions and conditional moments. It performs no new fit, hyperparameter search, null simulation, significance test or support selection. All regional predictions remain fold-specific.

Each distinct unordered pair in a cell with k measured species has weight 2/k². Cells receive equal weight within a block, blocks equal weight within a window, and the six windows equal weight in the global summary. The source-taxonomic classes are BF = different families, BG = same family but different genera, and WG = same genus. These ranks are not evolutionary-age bins.

Wing Q uses the sum of squared distances across standardized log aspect ratio and log wing loading. Positive signed gain means lower final Q squared error under PHY. Contributions can be negative or cancel; they are not percentages of ecological variance explained. Taxonomic class contributions below are allocations of the complete Q-error difference, not separately tested class-specific prediction errors.

## 3. Where the known gain and failures are assigned

### Equal-window mean: taxonomic class × predicted component

{table(['Pair class', 'Mean-distance gain', 'Covariance-distance gain', 'Net allocated gain'], component_rows)}

The mean component is a change in distances between predicted means. It is not the difference in individual-trait mean-prediction MSE. Likewise, the covariance component is the contribution of changing the full saved conditional covariance to final error, not an ablation comparing a fitted model with and without uncertainty.

### Every region, retaining the failures

{table(['Window', 'BF net', 'BG net', 'WG net', 'Total TAX − PHY gain'], region_rows)}

The exact six component values for every region are in [region_global_decomposition.csv](ext13_wing_fd_error_attribution/region_global_decomposition.csv). Their full signed distribution appears in the saved figure.

- **Africa:** the BF mean-distance allocation is −0.301890812; its covariance allocation offsets +0.056776333. BF net −0.245114479 accounts for most of the regional negative total. This does not establish that all species in those families are poorly predicted.
- **Australasia:** BF mean and covariance allocations are both negative (−0.101410141 and −0.063282636). The BG mean gain (+0.124212495) is almost canceled by BG covariance (−0.125144800). These opposing contributions remain visible.
- **East Asia:** all three taxonomic net allocations are positive. BF covariance (+0.241089458) is a substantial positive component here, despite the negative global covariance subtotal.
- **Europe:** positive BF and BG allocations offset a negative WG allocation (−0.059749641).
- **North America:** BF mean-distance gain (+1.019854714) is large. Negative BG and WG covariance contributions (−0.202562575 and −0.108359182) offset part of it.
- **South America:** BF mean-distance gain (+0.529336840) dominates the positive regional net. Its BF covariance component is negative (−0.047097709).

Four of six windows improve against TAX; Africa and Australasia worsen. The original requirement to improve against both TAX and IID in every window is still unmet. This decomposition adds no independent geographic support.

## 4. Why point prediction and Q prediction rank differently

### Original and matched geographic weights

{table(['Window', 'TAX equal-species MSE', 'PHY equal-species MSE', 'TAX geographic MSE', 'PHY geographic MSE'], point_rows)}

Both point diagnostics average squared standardized errors over two trait axes. Within each window, the geographic diagnostic gives species i weight u_i = Σ_c w_c I_ci/k_c; these weights sum to one. It therefore uses exactly the primary cell/block/window geography. Each fold's errors are calculated before averaging across windows.

Changing weights flips only South America's point-model ranking; East Asia already favors PHY. The global ranking remains TAX-favorable. Thus weighting contributes to a regional ranking but does not explain away the global disagreement between point and Q performance.

For the geographically weighted global point error, the centroid and centered terms are:

{table(['Model', 'Point MSE', 'Centroid term', 'Centered term'], [[m, f"{g[m + '_trait_point_MSE']:.9f}", f"{g[m + '_trait_centroid_MSE']:.9f}", f"{g[m + '_trait_centered_MSE']:.9f}"] for m in ['TAX', 'PHY']])}

Point MSE equals centroid plus centered error in every cell. PHY has slightly smaller global centroid error but larger centered error. Removing a shared shift therefore does not make its centered trait-mean error globally superior.

Centered point error is still not mean-only Q error. Algebraically, with δ_i = μ_i − z_i and cell-weighted centering, Q(μ) − Q(z) = 4Σ_i p_i(z_i − z̄)·(δ_i − δ̄) + 2Σ_i p_i‖δ_i − δ̄‖². The cross-term also depends on the direction of mean errors relative to observed trait contrasts. Expected Q additionally includes the conditional-covariance term. A lower scalar diversity error can therefore coexist with a higher point MSE; no new biological causal claim follows from this identity.

## 5. Fixed pair and species readouts

All pair/species contributions are retained. The following rows use the protocol's fixed rule: largest five absolute net signed contributions, exact ties broken lexicographically. They were not selected by a new significance test.

### Global pairs

{table(['Rank', 'Pair (source names displayed)', 'Class', 'Mean', 'Covariance', 'Net'], pair_rows)}

The largest absolute global pair contribution is adverse: *Austronomus australis* / *Nyctophilus geoffroyi*. In Australasia its regional contribution is −0.162658290. North and South America's fixed top-five pair lists each involve *Tadarida brasiliensis*. This concentration is visible in the fixed ledger, but no pair was removed or refitted.

### Global species under the half-endpoint convention

{table(['Rank', 'Species', 'Mean', 'Covariance', 'Net'], species_rows)}

Each pair's contribution is split equally between its two species. This is an allocation convention, not a species' causal influence or the effect of deleting it. The global *Tadarida brasiliensis* value combines different held-window predictions; it is not computed from one pooled prediction. Original exact source keys are preserved in the CSV files.

## 6. Exact accounting and independent verification

For each cell, e_T = Q_T − Q_obs and e_P = Q_P − Q_obs. The total gain is e_T² − e_P² = (Q_T − Q_P)(e_T + e_P). Each class/component receives its TAX-minus-PHY Q difference multiplied by that same full error sum. The six contributions sum to the original cell gain before hierarchical averaging.

Expected pair distance is ‖μ_i − μ_j‖² + trace(S)(C_ii + C_jj − 2C_ij). Off-diagonal covariance and the saved common-intercept uncertainty are retained. The moments are conditional plug-in quantities; covariance-parameter and individual-tree uncertainty are not newly integrated.

The separate per-model class loss allocation is b_mg e_m, with b_mg = Q_mg − Q_obs,g. These three losses sum to model squared error. Their classwise TAX-minus-PHY differences need not equal the symmetric gain allocation because the conventions distribute cross-terms differently. Neither allocation is substituted for the other.

Execution receipts:

- Protocol commit: `36be501b45415b91a79ad01afde4f5692e27fe42`; protocol SHA256 `94c4b565b07cf9213bcf0a294254d934e96b43193e484af22a1f2074f18078eb`.
- Implementation freeze: `ad8d2ef52ceda1a9b3e39216bafe55afdb2de0cf`; script SHA256 `9f833ac6c9d2a4acf76d2b463aaa596a8dfb3199fd2f9af455bc7a16d73677fd`.
- The fixed production implementation ran once successfully. Its **{r['numerical_audit']['checks']:,} numerical checks** have maximum absolute discrepancy **{r['numerical_audit']['max_abs_error']:.16g}**.
- The independent implementation imports no production analysis module. It enumerates unordered pairs within each cell from original ranges, observed traits and saved moments. Its **{independent['checks']:,} checks** pass; maximum absolute discrepancy **{independent['max_absolute_discrepancy']:.16g}**. It reconstructs all cell, block, window, pair, species, class and point-diagnostic tables.
- Separate export QA verifies the complete original output manifest, deterministic top-five ranks, archive integrity, and every native-grid band against the CSV. Its status is **{export['status']}**; details are in [export_review.json](ext13_wing_fd_error_attribution/export_review.json).

The native artifact has 15 bands on the original 142 × 360 EPSG:6933 grid, with exactly 7,976 finite pixels per band and the original affine transform. Other pixels remain undefined. It maps error allocations over range-based potential assemblages, not observed local communities or actual vertical occupation.

## 7. Saved decision and project state

**Close EXT13 as an exact descriptive attribution.** Preserve the between-family concentration, the two regional failures, the adverse within-family allocations, and the surviving point-versus-Q ranking difference. Do not upgrade this result to a new hypothesis test, a significant phylogenetic effect, a close-relative prediction advantage, or a calibrated high-dimensional SDM.

EXT12's decision remains `PHYLOGENETIC_FD_TRANSFER_NOT_CONSISTENT_ACROSS_REGIONS`, with broad adoption false. All work stays on `prospective/dual-role-foliage-external-20261206`; main is not merged.

The ancillary [resource-support audit](ext13_wing_fd_error_attribution/resource_support_audit.md) records why earlier resource-beta and roster-expansion routes were not repeated. On the original 58 held areas, even the full 179-species source family gives at most 28 nonempty areas in the same six informative groups. The 49-to-25 expansion was already completed in B58R. Parallel B60D/B60E results and the distinct outcome/contrast used here are recorded as selection context, not combined as new independent evidence.

All tables, scripts, original execution receipts, independent reviews, figure sources and byte manifests are in [ext13_wing_fd_error_attribution](ext13_wing_fd_error_attribution/README.md).
"""
    (base.parent / "STAGE_B59_EXT13_WING_FD_ERROR_ATTRIBUTION_DECISION.md").write_text(report)
    readme = """# EXT13 release — fixed wing-diversity error attribution

**Complete, independently verified descriptive attribution.** The original EXT12 no-adoption decision remains in force. See [the decision](../STAGE_B59_EXT13_WING_FD_ERROR_ATTRIBUTION_DECISION.md) for the complete interpretation and all regional exceptions.

## Read the result

- `result.json` contains the fixed comparison, source scope, all global/regional/class readouts, original adoption decision and production checks.
- `region_global_decomposition.csv`, `class_decomposition.csv` and `species_prediction_diagnostics.csv` are the compact exact tables.
- `cell_decomposition.csv.gz`, `block_decomposition.csv`, and full pair/species tables retain all signed contributions. `top5_pairs.csv` and `top5_species.csv` are deterministic summaries, not tests.
- `native_error_attribution.npz` has 15 bands, the original 142 × 360 EPSG:6933 geometry and exactly 7,976 valid cells per band. Negative values are meaningful.
- `wing_fd_error_attribution.png` / `.svg` are the presentation figure. The unchanged production figure remains `regional_signed_gain.png` / `.svg`. `plot_metadata.json` records the plotted values and source hashes.

BF means different families; BG means same family/different genera; WG means same genus. Q sums squared standardized differences over two log-wing traits. A positive gain is a reduction in complete Q squared error from TAX to PHY. Pair/species allocations are not causal effects, local coexistence measurements, phylogenetic-age bins or fractions of explained variance.

## Verify the stored release without recalculating predictions

Run from the repository root:

```bash
python prospective/macro_layered_sdm/ext13_wing_fd_error_attribution/verify_release.py prospective/macro_layered_sdm/ext13_wing_fd_error_attribution
```

`release_manifest.json` covers the delivered files and the top-level protocol/decision; `verification.json` records the release check. `output_manifest.json` is the unmodified manifest produced by the one successful empirical attribution run. `independent_review.json` and `export_review.json` document separate mathematical and export verification. The original EXT12 release remains in the sibling `ext12_phylogenetic_fd_transfer` directory at commit `8a3523f2a172ada46316eb57dc21468b9e2e6d0e`.

## Reproduce the fixed attribution if a numerical rebuild is needed

The work is already complete; these commands document reproducibility and do not imply that a repeat fit is required. Install the versions in `requirements.txt`. Provide the original B54 artifact `15909063358` ZIP at the indicated path; SHA256 must be `1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f`. The source EXT12 manifest is pinned to `4b31ec843c6f0cb0b547aec8d89b1b9b8a7abbb621b0fca0b574753597b1c2cd`.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python prospective/macro_layered_sdm/ext13_wing_fd_error_attribution/run_ext13.py \\
  --ext12-source prospective/macro_layered_sdm/ext12_phylogenetic_fd_transfer \\
  --range-zip ext12_work/inputs/15909063358.zip \\
  --protocol prospective/macro_layered_sdm/STAGE_B59_EXT13_WING_FD_ERROR_ATTRIBUTION_PROTOCOL.md \\
  --protocol-commit 36be501b45415b91a79ad01afde4f5692e27fe42 \\
  --protocol-sha256 94c4b565b07cf9213bcf0a294254d934e96b43193e484af22a1f2074f18078eb \\
  --out ext13_reproduction

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python prospective/macro_layered_sdm/ext13_wing_fd_error_attribution/independent_replay.py \\
  --ext12-source prospective/macro_layered_sdm/ext12_phylogenetic_fd_transfer \\
  --range-zip ext12_work/inputs/15909063358.zip \\
  --production ext13_reproduction \\
  --out ext13_reproduction_independent_review.json
```

No optimizer or new model fit is used by either script. `--prepare-only` on the main script verifies original source hashes, schema, roster and support without calculating components. Outputs should go to a fresh directory to keep the stored release immutable.

## Ancillary resource-support audit

`resource_support_audit.md` / `.json` preserve source admission and the overlap review that selected this bounded next step. They are not an EXT13 effect result. The source-only reproduction uses B54 artifact `15909063358`, B58V artifact `15977111477`, and the pinned TDWG geometry included as `resource_support_sources/level3.geojson`:

```bash
python prospective/macro_layered_sdm/ext13_wing_fd_error_attribution/reproduce_resource_support_audit.py \\
  --b54 ext12_work/inputs/15909063358.zip \\
  --atlas ext12_work/inputs/15977111477.zip
```

The script reads only range support and the documented area crosswalk/held-area support columns for this audit. It does not refit or rescore the resource model. Source/member hashes, CRCs, the full taxon/area rosters and parallel-stage context are in the receipt. Raw source ZIPs are reused rather than copied into this release.
"""
    (base / "README.md").write_text(readme)


if __name__ == "__main__":
    main()

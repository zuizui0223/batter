# Geometry-centred evidence supplement — v1.0 (10 December 2026)

## Evidence policy and previous record

This revision is an outcome-aware synthesis of overlapping secondary analyses, not a new prospective omnibus test. G1–G4 reuse the archived field inventory or previously fitted atlas. Treat forests, condition pairs, taxa, geographic cells, tree draws and simulations according to their actual dependence structure, never as interchangeable independent studies. No reclassification of previous positive/negative decisions. The previous [118-row adjudication ledger](HISTORICAL_COVERAGE_v0.9.8.csv) remains intact (90 retained/added, 10 partial, eight separate, ten unverified exclusions); prior [S11–S17 and source audit](HISTORICAL_COVERAGE_AUDIT_v0.9.8.md) are the detailed evidence index. The [original Letter](MANUSCRIPT_EN_v0.9.8.md) and [NDT supplement](NDT_SUPPLEMENT_EN_v0.9.md) remain authoritative for original estimands and all sensitivities. Do not infer that the 118 entries are independent effects or that all new branches have been exhaustively audited.

## G1. Species baseline and local calibration

[Fixed source decision](https://github.com/zuizui0223/batter/blob/4b0f5dc717b3dc5d8f94064bbdd491a0ef79c51a/prospective/held_forest_configuration_spine/DECISION.md) — 48 fitted models; 4,966 saved-prediction and pairwise-Rao readback checks. See PROTOCOL.md, run.cjs, RESULT.json and four prediction ledgers at the same commit.

| Capture evaluation | Forests | Taxa | Target rows | M0 MSE | M1 MSE | M1 rank | M0 TV MAE | M1 TV MAE |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Cold ≥5 |14|27|151|3.609111|2.211699|.706423|.378949|.149212|
| Cold ≥10 |12|17|86|2.598540|1.523389|.747454|.364441|.140906|

Cold ≥5 passes the broad species/forest support gate. Higher cutoff and acoustic arms do not; retain all scores in archive. M0 implies zero species differences and zero trait partition. No cross-endpoint relative improvement comparison establishes a predictability hierarchy. Anchor-assisted primary 11 forests/27 taxa/138 rows: M0/M1/M0a/M2/M3 MSE 2.813594/1.967662/2.306590/1.890973/1.701520; M2 vs M1 fails deletion robustness. M3 vs M2 improves gap and TV on primary, reverses MSE and gap direction at >=10; local anchors and target genera are disjoint, but donor baseline can contain target genera from other forests. This is not a complete unknown-forest forecast, and rank preservation is built in. Use Fig. 2 and Fig. 4 context, not a universal response mechanism.

## G2. Nonzero functional benchmarks

[Fixed decision and complete inputs](https://github.com/zuizui0223/batter/blob/cc376a975189a77c63a17bfd948aad15408f8b2d/prospective/held_forest_configuration_spine/STRONG_FD_DECISION.md). Reuse frozen M1 predictions. Same exact trait roster in each target/donor intersection; median 3 species; 2–3 donor forests. No target count in predictions. MAE of between-layer fraction:

| Arm | Domain | Zero | Donor mean F | Donor median F | F(mean q) | M1 |
|---|---|---:|---:|---:|---:|---:|
| primary 12 forests/16 taxa/42 rosters | digit |.082240|.094919|.090451|.082416|.078079|
| primary | PF |.095386|.102585|.107568|.098075|.090098|
| >=5 common taxa, 4 forests/7 taxa | digit |.037629|.029028|.029028|.033667|.032549|
| >=5 common taxa | PF |.062846|.059299|.059299|.053649|.060654|
| >=10 counts, 5 forests/8 taxa | digit |.120070|.088542|.088542|.091335|.101598|
| >=10 counts | PF |.121571|.124787|.124787|.111762|.106151|

Primary M1 vs mean-F improvements 17.74% and 12.17% (8/12,7/12, all scoring-forest deletions positive); median and mean-q comparisons do not both pass for both axes. Neither domain beats zero robustly on matched primary. Bias digit −.015126, PF −.048891. Both strict arms fail broad support, acoustic only three forests. Whole-target results use unequal donor rosters and cannot substitute for matched analysis. Complete source files: STRONG_FD_PROTOCOL.md, strong_fd.cjs, STRONG_FD_RESULT.json and four ledgers at pinned commit. Main Fig. 4: show absolute errors on common targets, not ratio plots across unrelated estimands.

## G3. Observed trait–allocation geometry

[Decision and source archive](https://github.com/zuizui0223/batter/blob/07bb56d4d199a843a252f882f5045f043d4a8add/prospective/held_forest_configuration_spine/FD_ALIGNMENT_DECISION.md). Rename earlier H (heterogeneity) to R in the article to avoid conflict with horizontal suitability H. Same numerical quantity. F=RG, R=Var_p(q)/[m(1−m)], G=sum squared weighted covariances/(Var_p(q) times total weighted trait variance). Derived from the pooled/within/between Rao identity, with squared Euclidean distance. F and G are unsigned. Raw F is not the earlier null-subtracted VNV6a statistic. For R=0, F=0, G undefined; zero convention only for arithmetic; no such cases in this run. Exact symmetric finite-change terms are descriptive accounting, not independent predictors or explained variance.

| Primary transform | Raw ordering reversal (forest-pair weighted %) | Conditional mean (%) | Alignment share of absolute change in digit−PF F (%) |
|---|---:|---:|---:|
| Nominal effort corrected |68.18|31.75|72.76|
| Raw recorded |59.09|26.10|65.93|
| +0.5 effort corrected |59.09|32.44|75.71|
| Cap30 +0.5 effort corrected |59.09|31.20|72.61|

Seven forests, 12 condition pairs, 11 distinct forest pairs. 1,999 exact conditional tables per comparison (27,986 across primary/strict); fixed margins include species pooled upper and panel A upper total. Source row and prior F checks, exact DP normalizer, pairwise Rao identities, margin checks and separate saved-output arithmetic all passed. No pooled independent-pair significance claim. Every incident-forest deletion positive for reversal excess in all transforms, outcome-aware diagnostic. Primary raw reversals 8/12; median smaller absolute D among reversals .00229, minimum .0000276. Strict ten-record support two pairs/three forests, one reversal; cannot establish generality. Mean |Δ(G_digit−G_PF)| below reference in all four primary transforms; opposite-direction F changes not enriched. The major example (Amana–Paracou) is not independent of prior VNV6a comparisons.

Example: 13 shared taxa; R .456574→.570924; G_digit .110626→.150487; G_PF .029622→.497630. Raw digit/PF F .050509/.013525→.085917/.284109. Difference change −.235177 = R term −.015216 + G term −.219960. Both F values increase. The pair-local relative-alignment change .428147 exceeds conditional mean .107294 (reference tail .009, no multiplicity correction). Main Fig. 3. Complete reference: FD_ALIGNMENT_PROTOCOL.md, fd_alignment.cjs, FD_ALIGNMENT_RESULT.json, FD_ALIGNMENT_primary_LEDGER.json and FD_ALIGNMENT_count10_LEDGER.json.

## G4. Conditional atlas accounting

[Decision](https://github.com/zuizui0223/batter/blob/f179cd5a6630d0ab14c28f553d9589a49acb0766/prospective/held_forest_configuration_spine/ATLAS_ALIGNMENT_DECISION.md), with protocol and original artifact pin. Existing 25 modeled taxa/491 parents/18,639 fine cells; primary 480 parents/18,474 fine cells with both guilds. Common skeletal/PF 18 taxa globally, 8–17 locally; common physical/skeletal/PF ten taxa globally, 6–10 locally. No imputation. PF already enters q. Fine-cell products are averaged before parent aggregation. Same species/weights between axes within a cell; species roster varies between cells.

Baseline R–F Spearman digit .91901, PF .74075; top120 overlaps 99 and 63. Three-domain common roster top overlaps physical 63, digit 108, PF 89. Exact-roster cohort, equal weight and 5-degree-block controls remain descriptive and do not correct spatial uncertainty. G and F share factors; high correlation is not independent ecological validation.

Mass-preserving symmetric scenario: digit .07529619→.06690140, PF .09198404→.10531600. 376/480 digit down PF up, 24 reverse; 400 opposite signs, 80 others. Equal species weights: 391 opposite (367/24); all-three common roster 459 (432/27), equal weights 462 (436/26). Difference change −.02172675 = R −.00046883 + G −.02125792; absolute alignment share 93.78%, common three-domain 95.15%. All-taxa modeled layer mass fixed; trait subset mass not necessarily fixed. Capped lower-only intervention instead decreases both domain means; 93 cells skeletal up PF down, zero opposite. Do not present opposite directions as universal or an empirically observed response. Prior NDT7 original physical/skeletal means both decrease ~15% in capped arm; NDT13 scenario sensitivity 39/480 at joint 90% and 26 cross-arm overlap. No calibrated geographic risk.

Locally executed atlas bundle batter_atlas_alignment_20261210.zip SHA256 4fe7d516dab19e4c00390c9db6093169182f6ad86cda54b67b7c5418e8cd54d8. Includes 38,576 parent rows, script, JSON, readback and maps; persistent deposition pending. Decision and protocol already on research branch. Original immutable artifact 16153971970 SHA256 d6e15c27780b78de8f053429e67ed95115d4d74aa8894fb8d9deb56b2d870d36. Main Fig. 5: distinguish baseline atlas, interventions and residual scenarios.

## G5. Mechanism boundaries and recent follow-ups

These are separate endpoints and conditional supports, not extra independent confirmations of G1–G4. Keep historical source ledgers. Recent branch decisions:

- [Fruit-guild gap control](https://github.com/zuizui0223/batter/blob/23787dc859bb14c4ab7d797a2eaae73f92e0a37b/prospective/amana_floodplain_guild_contrast/GAP_CONTROL_DECISION.md): disjoint-forest matched variation difference +.917113; same-data common-range linear −.116980, nearest +.142962 sensitive; no general boundary.
- [Multilayer components](https://github.com/zuizui0223/batter/blob/0137655ae0b701f941962390d720ca1cbd92d4d0/prospective/amana_floodplain_guild_contrast/MULTILAYER_COMPONENT_DECISION.md): one four-stratum campaign, 19 shared taxa, mean-rank correlation .9279, normalized-width .6127 versus null median .7880; cubic residual shape unresolved. Not independent forest replication.
- [Nested shrinkage control](https://github.com/zuizui0223/batter/blob/faec3ec97b5ee0fca8edfb3170898f192e0d12a0/prospective/nested_gap_shrinkage_control/DECISION.md): strict nested support zero, alternative training-only regularization comparators do not establish robust factorization superiority.
- [Coherent food allocation](https://github.com/zuizui0223/batter/blob/723c619c78a51f0d8d175c0774a448b5c422e302/prospective/coherent_genus_block_allocation/DECISION.md): historical food beyond forearm improves held-forest conditional loss 6.548/9.782/8.178%, strict genus-block support stops, digit independent gain unresolved. Known totals including total upper count supplied; no height calibration.
- [Measured prey](https://github.com/zuizui0223/batter/blob/a63f49f6c4baeb2aa6320bf60ab84f555cb2aedf/prospective/prey_access_detection_field/DECISION.md): exact 20-site matched subset, prey additions fail joint site/date gate, no measured vertical access. Original source Herrera Krings et al. 2022 DOI 10.1016/j.baae.2022.05.002.
- [Sensory geometry](https://github.com/zuizui0223/batter/blob/b90f2cf5ab1a24c0032960d9d544674c53dd0416/prospective/sensory_access_window/DECISION.md): three bats, fixed task, matched strength contrast +12.97 pp, held-bat CE improves 1.39% with geometry, 1.79% with interaction beyond attenuation. Original masking result not newly discovered; no cross-species field calibration. Wagenhäuser et al. 2020 DOI 10.1242/jeb.224311.
- [Similar bandwidth contrast](https://github.com/zuizui0223/batter/blob/99069a7cbdda75ee21650b98f104edf5f591a7ef/prospective/species_access_comparison/DECISION.md): published means, not individual-level fit; two species with similar bandwidth differ in attack thresholds, no trait attribution; field data admission stopped (401/403).

For broad morphological and horizontal macro results, see v0.9.8 Sections 2–4 and S11–S16. For nonfocal omission/phylogenetic scenarios and residual sensitivity see NDT8–14. Do not call changes in modeled functional partition loss of ecosystem functions, or the individual tracking manuscript corroboration of the species-level mechanism. 

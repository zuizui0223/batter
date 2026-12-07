# Figure plan and captions — v0.4

Retain Figures 1–2 and supplementary S1–S4 with their original v0.3 captions, files, and numerical data. The full captions are in [FIGURE_PLAN_AND_CAPTIONS_EN_v0.3.md](FIGURE_PLAN_AND_CAPTIONS_EN_v0.3.md). New Figures 3–4 and S5 are generated from saved, source-pinned numeric summaries, not from new model fits. Editable SVGs are included; the figure inputs and generator are [figure_inputs_v0.4.json](figure_inputs_v0.4.json) and [build_figures_v0.4.cjs](build_figures_v0.4.cjs). Values are reproduced at the available source precision. New figures are not direct field photographs, occupancy maps, or fitted confidence intervals.

| Figure | Placement | Evidential role |
|---|---|---|
| 1 | 3.1 | Regional mapped richness vs plant-diet composition |
| 2 | 3.2–3.3 | Documented food geography and descriptive taxonomic partition |
| 3 | 3.4–3.5 | Broad functional-space prediction versus within-family discrimination; conserved recorded allocation and block-transfer limits |
| 4 | 3.6 | Forest-specific differences and conditional cancellation reference |
| S1 | Supplement S1 | Matched evolutionary-depth result |
| S2 | Supplement S1 | Shot-aggregation audit |
| S3–S4 | Supplement S1 | Capture and acoustic associations, unsuccessful transfer |
| S5 | 3.7 and Supplement S5 | Scenario geography, decomposition and stronger calibration references |

## Figure 3. Functional-space association and recorded vertical allocation.

(A) Whole-family-held flight-space label cross entropy for 61 species (14 open, 47 clutter) in twelve families. Blue: skeletal size plus fixed dated Brownian covariance; teal: additional relative elongation and third-to-fifth digit ratio. The four fixed latent standard deviations are sensitivities, not estimated population phylogenetic signal. Predictions use approximate joint coefficient/latent uncertainty; the dashed line is the training-prevalence reference. (B) Family-equal conditional orientation loss for 54 dependent discordant pairs in three mixed-label families; dashed line is uniform orientation. This is not the original GV8 conditional-pair regression. (C) Working REML latent heterogeneity shares for separate capture (89 taxa, 16 forests) and acoustic (44 taxa, nine forests) models, excluding working sampling variance. The methods and supports differ; no method contrast is inferred. (D) Forest-equal held Bernoulli loss from common and phylogeny-aware models; with five capture forests jointly withheld, the individual-forest improvement does not persist. The two sets of analyses concern different ecological endpoints and do not identify a direct mechanism linking digits to actual flight height. Sources E16–E19.

[Editable SVG](figures/fig3_functional_vertical_v0.4.svg)

## Figure 4. Forest-specific differentiation exceeds the additive allocation reference.

(A) Mean absolute between-forest difference in species total variation (TV of upper/lower composition), with minimum five records (35 pairs, 11 forests) or ten records (10 pairs, six forests). Vertical dashed lines mark observed values; dots and horizontal intervals give the means and 2.5th–97.5th percentiles of count references, not confidence intervals. All references preserve admitted rosters, each species-panel count total, species upper-count totals and panel upper-count totals. The beta-binomial dispersion parameters 0.05 and 0.15 are fixed sensitivities. Four chains of 1200 retained draws per scenario. (B) Observed cancellation 1−mean|M+V|/(mean|M|+mean|V|) versus the binomial and 0.15 dispersion references (minimum five records); different trait metrics use different supported rosters. Acoustic trait means call-trait diversity in the capture dataset, not acoustic observation data. (C) Mean absolute membership and common-species allocation components for the same primary TV contrast. Reconstructing M and V jointly retains their arithmetic dependence. A high cancellation fraction without an unusually small net difference does not imply ecological stabilisation. The reference uses observed margins; it is a diagnostic of recorded allocation, not a forecast or a test of adaptive compensation. Sources E21–E22.

[Editable SVG](figures/fig4_context_null_v0.4.svg)

## Figure S5. Conditional vertical diversity: geography and calibration.

(A) Spearman association between coarse canopy height and species TV or between-layer fractions of phylogenetic, wing, call and diet Rao diversity in four allocation scenarios. All share 71 taxa, 619 supported cells and the original horizontal weights. Correlations are model-derived and not independent samples or observed effects. (B) Mean absolute component shares for 958 adjacent supported edges (612 connected cells), new REML canopy scenario. Membership, shared-species horizontal weights and allocation sum exactly as signed components before absolute normalization; percentages do not measure causal variance explained. (C) Forest-equal TV mean absolute error of saved predictions, zero differentiation, training-forest mean and count-aware simulations, for one-forest (13) and jointly held five-forest evaluations. Overdispersed references use fixed 0.15. Simulations condition on recorded totals; they do not demonstrate deployable prediction of an unsurveyed forest. No map model promoted. Sources E23–E25.

[Editable SVG](figures/figS5_atlas_support_v0.4.svg)

## Submission production

The three new vector figures are generated and retained. Final journal-specific dimensions, typography, raster/PDF exports and rendered-image review are later production work, not claimed complete here. Existing PDF/PNG/SVG figure sets for v0.3 are unchanged.

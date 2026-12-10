# Revised five-figure plan and legends — v1.0-geometry

Status: figure design and numerical specification, not a claim that five final publication figures have been rendered or deposited. Existing v0.9.1 figures remain frozen. All proposed values below come from pinned results indexed in GEOMETRY_SUPPLEMENT_v1.0.md. No new fits. Use consistent trait colors (digit/wing vs PF), filled symbols for observed records, open symbols or shaded headers for conditional scenarios. Explicitly distinguish field observations, held-out predictions, and modeled scenarios. Error bars only when the source supports their definition; do not add iid confidence intervals to overlapping forest pairs or map cells.

## Figure 1. From conserved affinities to trait-specific vertical partitioning

A: conceptual contrast: identical species and horizontal trait roster, identical overall upper/lower allocation mass and species-allocation heterogeneity R, but different trait alignment G. Two stylized strata, categorical trait colors. Label as schematic.
B: exact identity F=RG and symmetric finite difference ΔF=mean(G)ΔR+mean(R)ΔG. Define F as fraction of pooled squared-Euclidean Rao assigned between layers, not total functional diversity.
C: survey scope: 89 capture taxa/16 forests (75/14 Neotropical), 44 acoustic taxa/9 forests. Mapping of forests only with verified coordinates; label overlapping methods and panels, not independent studies. Include subset diagram for G1 27 taxa/14 forests, G2 16/12 and G3 seven forests/11 forest pairs. Avoid implying nested supports where they differ.

## Figure 2. Species affinities and their limited transfer

A: simpler REML phylogenetic latent fractions capture 71.8%, acoustic 69.2%; expanded capture baseline 62.55%, forest-context phylogenetic covariance 31.34%. Different model denominators; use separate panels and no heritability label.
B: original external digit-shape comparison (four forests): pair-order accuracy 58.5→73.8%, gap MAE increases 14.0%. Broad wing classification and strict forest-and-genus-held digit gains in accompanying text; preserve source uncertainty.
C: G1 fully held forest, 27 known taxa/14 forests. M0 vs M1 MSE 3.6091→2.2117, gap MAE1.4806→1.2604, rank0.5→.7064, layer-TV MAE.3789→.1492. Plot separate scales, not percent changes as an inherent predictability hierarchy.
D: anchor-assisted M2→M3 primary MSE1.8910→1.7015, higher-count1.4335→1.4936; distinguish local-anchor calibration from cold holdout. Negative original five-forest block and strict/unknown genus support in caption. Source: G1 and v0.9.8.

## Figure 3. Functional axis ordering can change with no change in roster

Main evidence, observed records not true height.
A: same 13 taxa at Amanã and Paracou, raw effort-corrected between-layer F (digit5.05→8.59%, PF1.35→28.41%). No null subtraction. Both increase, dominance reverses.
B: components R .456574→.570924; G_digit .110626→.150487; G_PF .029622→.497630. Waterfall of Δ(F_digit−F_PF): R −1.5216pp, G −21.9960pp. Absolute G share93.53%, not explained variance.
C: 12 condition comparisons across seven forests/11 forest pairs; raw sign reversal weighted 68.18% versus conditional reference31.75%, raw59.09/26.10, pseudocount59.09/32.44, cap30 59.09/31.20. Reference margins fixed per pair, no pooled p. Add actual counts8/12 primary and strict1/2, near-tie median minimum difference .23pp.
D: important negative result: primary |Δ(G_digit−G_PF)| observed .23550 versus reference .24384; all four transform mean excesses negative. Absolute ΔF_digit .07684/.05126 and ΔF_PF .16643/.05903 observed/reference. Do not portray empirical opposite-direction trade-offs as general. Source G3, linked to prior VNV6a, not independent.

## Figure 4. Trait partitioning has limited held-forest transfer

A,B: matched-roster MAE of digit and PF F for zero, donor mean F, donor median F, F(mean q), and frozen M1; full values in G2 table. Primary support 12 forests/16 taxa/42 rosters, median three taxa. Highlight primary M1 vs donor mean improvement without claiming it beats every comparator.
C: higher-count and larger-roster sensitivity; plot MAE difference (donor mean minus M1) on matched targets with sign and support counts. Both strict arms fail broad taxon/forest gate. No cherry-picking.
D: observed versus predicted or bias panel: digit −1.51pp, PF −4.89pp mean signed bias on matched primary; show zero reference line. No claim of calibrated absolute FD. Source STRONG_FD_RESULT and ledgers.

## Figure 5. Conditional geographic consequences of the geometry

A: three maps on same 480 parent support and 18-taxon common skeletal/PF roster: R, F_digit, F_PF. R–F rank associations .919/.741; top120 overlap99/63. Fine-cell quantities averaged within parents. PF already used in q; maps not independent empirical evidence.
B: mass-preserving symmetric redistribution map, opposite-direction categories (376 skeletal down/PF up,24 reverse,80 others) and paired mean bars (skeletal7.530→6.690%, PF9.198→10.532%). Full modeled layer mass and horizontal weights fixed; trait-subset mass not necessarily fixed.
C: signed contrast change −2.173pp, R term −.047 and G term −2.126; absolute G share93.8%. Common three-domain roster and equal-weight sensitivities in supplement, no actual disturbance forecast.
D: residual-offset limitation from the distinct capped lower-only scenario: 353 fixed-model cells both physical/skeletal decline,39 joint ≥90% scenario-frequency cells,26 four-arm intersection. Label explicitly different scenario and trait domains. Do not assign those uncertainty frequencies to the symmetric skeletal/PF map. Keep conditional title on every map.
Sources G4 and NDT7/NDT13. Current local atlas archive has four maps but final composite panel rendering, vector files and source-verified figure readback pending.

## Placement decision

Previous fruit-guild/food/structure primary results shift to one bounded Results subsection plus S9–S15 and G5; neither the resource mechanism nor the SDM algorithm is the central claim. Previous phylogenetic geographic reconstruction and broad morphology are context/constraint evidence. Historical 118-entry ledger stays linked, not forced into five main figures. No additional analysis family authorized by this plan.

# U5A — coarse/fine conditional height allocation, exploratory
2026-12-05 JST. Motivation: U4A fixed MD1 models failed nominal-effort primary lower-height prediction at San Rafael. Its counts and previous scores are already known; this is a post-result exploratory follow-up, NOT a new preregistered independent validation. San Rafael is excluded from training and tuning. Latest parallel VNV2b (9308e3c1a4cb51c47e62f8d8e24bdce930c60fd7) supports common conditional dyad dispersion, not continuous height calibration; MD4B (9414521cb02c362c6a64920f2ffdef2e965d389e) shows aggregate channel mismatch, no detection kernel. Neither parameter is imported.

## Estimand and support
Let the coarse lower domain be [0,12] m and the upper (12,35] m, a working absolute boundary chosen to contain all nominal Paranapiacaba/San Rafael intervals, NOT a measured forest-layer transition. A coherent factorization preserves any existing coarse modeled mass m=P(z<=12) and replaces ONLY conditional density in the lower domain; upper density unchanged. m not newly estimated here; neither conditional lower counts nor San Rafael measure the lower-vs-upper mass. No upper extrapolation, atlas or operational change.

Use exact archived Paranapiacaba three intervals [0,3],[4,7],[8,12], equal nominal m2h 6300; Salto Morato first two intervals [0,3],[4,8], equal nominal m2h 52020. Condition on counts in these closed intervals only, exclude open-ended upper counts (not zero, not reassigned); omit noncontemporaneous Pedras Grandes, BDFFP unknown effort/source margins, and any forest with only one lower interval. Literal taxon names (no aliases); conditional total >=5 primary, >=1 and >=10 sensitivity. All literal training taxa, do not require morphological traits. San Rafael uses four strata, methods and Table 4 alternate bounds from U4A. Actual per-layer detection unknown; primary equal nominal effort; upper-two San Rafael multiplier .5/2 sensitivity shared by all models. Two training landscapes, one lower-only target landscape, no claim of geographic generality.

## Comparison
Z lower-domain flat intensity. L common slope in t=(z-6)/6. Q common slope plus quadratic t^2. S Q plus one ridge-shrunk species slope for each training taxon; unseen literal taxa use the common terms (zero deviation). Fit on both donor forests, then separate leave-one-donor-out comparison. Same rows across models; average exp(eta) over nominal envelope with positive quadrature, multiply nominal effort, normalize across sampled intervals. Forest-equal then taxon-equal fractional cross-entropy loss plus .05*sum(beta^2)/2 for all estimated coefficients; fixed .025/.1 sensitivity, no choice from San Rafael. Fit to donor counts only, no target labels in objective; report separate all source roster and exact old MD1-matched roster (from U4A_RESULT), donor-known vs donor-novel. Held donor comparison for >=5 nominal effort and all three penalties; other cuts evaluated at primary penalty. External methods geometry nominal effort primary; alternate geometry and .5/2 sensitivities. TV and count-weight CE secondary. Report all comparisons regardless of sign. Numerical gradient finite difference, convergence, mass closure, finer quadrature check. A coarse/fine decomposition is mathematically coherent but not proof of distinct biological processes. Do not promote any fitted model based on two donors and one already-inspected target; assess whether within-low prediction is even supported. If donor held performance and external nominal performance do not support learned fine structure, retain flat lower conditional as a conservative scenario, not actual uniform use.

Exact inputs:
{
  "south": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/southern_tables.csv",
    "2bea0e78993fc2fefaf269cb7d14d02663ec6e2f"
  ],
  "salto": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/resource_reversal/salto_captures.csv",
    "a95e516c7bb4d636f90badce91aab150e71ffb05"
  ],
  "san": [
    "prospective/integrated_3d_sdm/U4A_san_rafael_counts.csv",
    "3ca2e6239f9cc21ccb23c3781c12c024090b729c"
  ],
  "old": [
    "prospective/integrated_3d_sdm/U4A_RESULT.json",
    "2fbba4ac26b5d74a17c140b503009a425465d29c"
  ]
}

# FD37-W — nonzero magnitude baseline and conditional assignment challenge, 2026-12-05

**Decision: NONZERO_MAGNITUDE_BASELINE_GATE_FAIL; CONDITIONAL_ASSIGNMENT_INFORMATION_RETAINED.** Frozen post-outcome protocol 5ac51ba2f91f1c34c2e8b2c4ae5bec4510eb3fb1, parent FD36-W decision 7c9cff1e9e065ebcba9dfd74bcb89f6432837b74. No new fit, field observation or operational SDM update. This is a retrospective comparator challenge, not a confirmation trial.

Sources: exact FD36-W ZIP SHA256 18acc555d3c8d206c01563865e947094e03b5f05a18382d91f0efc6010f6adcf, CRC and all 16 member hashes; original physical archive SHA256 fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09, primary CSV SHA256 99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b. All 360 prior candidate folds reconstructed with exact support, 236 previously admitted folds; 15,188 archived species predictions and 3,968 panel-domain-model scores replayed. No alteration of q, traits, scoring metric or split. 305 nonzero-baseline fold-domain cases, 280 eligible; 2,120 donor panel moments, 3,622 scored cases on common nonzero support.

Training scalar baselines: only donor panels with >=3 taxa and both strata recorded, >=3 donor forests; equal conditions within each forest then forests equally weighted. Mean/median directly forecast B, not a q vector. Random assignment preserves the predicted q multiset, marginal upper share and roster. Analytic null mean 100 var(q)/[(n-1) w(1-w)]; null median and expected absolute loss by full permutation for n<=7, otherwise fixed seed 4,999 draws (common permutation orders). No observed test q used to estimate these baselines, except observed marginal shared in conditional mode. The permutation is not biological randomization or a causal test.

## Primary atlas18 capture, strict unknown species, physical wing traits, conditional

Common nine forests (Amana has only two eligible donor forests; excluded from common-support comparison but retained in all-support output). Errors in percentage points of B=between-layer Rao fraction, lower is better.

| Comparator | MAE | D MAE | Improved forests | Minimum delete-one gain | Gate |
|---|---:|---:|---:|---:|---|
| zero |11.213943|9.537391|8/9|.976070|pass|
| donor mean |12.003311|9.537391|6/9|.318406|pass|
| donor median |9.004382|9.537391|5/9|-1.499748|fail|
| permuted mean |10.182521|9.537391|6/9|.273965|pass|
| permuted median |10.216226|9.537391|7/9|.219407|pass|
| expected randomized absolute loss |10.211684|9.537391|6/9|.277088|pass|

Frozen overall gate false: D loses to donor median (5.92% larger MAE); it does beat its own permuted-assignment median by .678835 pp (6.65% lower MAE), so model-specific assignment is informative under this limited test, without demonstrating superiority over direct magnitude forecasting. D versus physical W 9.537391 vs 9.583026, gain .045635 pp, 5/9, delete-one minimum -.590384. No extra robust skeletal advantage.

## Sensitivity, same common support

| Split/condition | Donor median | D | Permuted median | Forests |
|---|---:|---:|---:|---:|
| species conditional |9.004382|9.537391|10.216226|9|
| species marginal-blind |9.004382|9.750468|10.222501|9|
| genus conditional |9.791153|10.667659|10.891518|8|
| genus marginal-blind |9.791153|10.605347|10.801488|8|
| species raw conditional |13.241741|11.619027|12.392299|9|

Marginal-blind D beats permuted median 7/9, minimum deletion gain .158882, but loses donor median. Unknown genus permuted-median gain only .223859 conditional, 3/8, delete-one minimum -.021473; no robustness. Raw-share D beats donor median on average but deletion minimum -.479246, so not a rescue; permuted median gain .773272, 7/9, minimum .218008. Cutoff10 atlas18 strict species all three formerly scored forests have only two donor forests eligible for scalar baseline, so common-support test stops rather than changing threshold. D versus W marginal-blind and unknown genus worsens on average. No other model promoted post hoc.

## Audit and reproduction

Initial run succeeded but independent readback exposed median midpoint selection at floating-point half-mass boundaries. Fixed only integer multiplicities for equal-forest/condition weighted median; ten donor medians changed, max 1.345939 pp. Primary scores and all comparator gates unchanged. Recomputed all conditions. 61,704 production numerical checks, 3,424 exact permutation cases and 544 Monte Carlo cases; max MC mean approximation error .048304 pp (analytic mean used). 150,838 independent readback checks, max discrepancy 5.33e-14; exact median verified by integer multiplicity expansion. Reproducibility ZIP FD37W_nonzero_baseline_challenge_20261205.zip, SHA256 f96d7df7aea4059f820f0f45693e4445f5385d381b6f56a21068be5e11c1c381, 13 hashed members plus manifest, CRC and readback hash verification. Script SHA256 399f118a6f54b6df57bb8bf047ede9fcb9d80c1eaea1780f634033285f699556; receipt 48cc3e354bc208d2c8cfaebac3cb7847377c49e7a65419f6d16c57e019ebe1c2; audit 2b0ac010d2692a80c6330c9f5e9b2b6f94202578b4a4a51478b6abc46026606a. ZIP delivered with full code, donor and scored results, and limitations; original source ZIPs required for replay and not redistributed.

## Stop

Close this model family on the reused field inventories: FD35-W scenario directions, FD36-W mean/radial gates and FD37-W stricter B magnitude comparison do not support calibrated vertical FD mapping. Preserve the conditional assignment increment and earlier physical/skeletal transfer evidence with scope limits. Do not modify main or operational SDM. Next distinct empirical target must use new source-disjoint species x stratum x effort observations, or explicitly separate independent occurrence-based macro sorting from true vertical use. No claim of true abundance, flight height, or independent ecological validation.

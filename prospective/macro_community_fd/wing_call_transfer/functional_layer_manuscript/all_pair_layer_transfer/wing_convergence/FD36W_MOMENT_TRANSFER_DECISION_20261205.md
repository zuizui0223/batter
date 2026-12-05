# FD36-W — separate functional moment transfer, 2026-12-05 JST

**Decision: PRIMARY_MEAN_AND_RADIAL_GATES_FAIL; CONDITIONAL_BETWEEN_LAYER_MAGNITUDE_SIGNAL.** Frozen protocol ac3584e60007070ac3464f208236ef7e6f6c7d31. Parent FD35-W 18ce07196d768a708fb319cb0332f3529acb974a. Distinct from other-branch FD36 (European recorded-label transfer). No new independent observations or structure predictors. Retain all negative calibration decisions; no atlas/operational SDM/main update.

Inputs: exact FD34-W archive d594fa32d818d0eb090cbe74bb90096a16c893bc81eb8c59793ce7fb0adbdaa5, physical archive fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09, primary CSV SHA256 99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b, exact 53 eligible species/144 rows; compact 20-tree BM kernel (53×53, 12 decimal rounding) c1d80faf579b20946d37565e498cc828663cfd23, blob baf6c89d8fcdd850a7fc06eb363decf3cf96ecc4, local SHA256 0c77183587e30fa184c631ea8e40e79151f4ceb2f3301842719e8338b2dd10ba. CRC, archive SHA256, exact Git blob and original 18-species common matrix verified. No local independent raw-tree reconstruction.

Training within-panel centered log odds with nominal effort offset, equal forests/conditions/species and ridge 1. Models Z=uniform, K=BM, S=K+mass (plus FL on atlas18), W=S+AR/WL, WR=W+panel-relative radial distance, D=S+digit ratios, DR=D+radial, WD=S+both. Raw share is alternative scoring/marginal transformation; training log odds use .5 counts in both. Trait scales for scoring fixed by FD33-W, model features standardized on unique training taxa (radial on rows). Entire evaluation forest withheld; strict species/genus additionally exclude all evaluation-forest taxa/genera meeting the selected roster/count cutoff from donors. Primary uses observed panel mean q as common constraint for all predictions (no individual test q used to fit coefficients); marginal-blind uses donor forest mean q. Both still know observed roster. Not pre-observation SDM, not measured true altitude or abundance.

360 candidate splits, 236 eligible; 3968 panel/domain/model scores, 15188 species prediction rows. Actual primary strict-species scored forests 14 physical53 capture, 6 physical53 acoustic, 10 atlas18 capture, none atlas18 acoustic. Genus 13/6/8/0. Cutoff10 strict species 10/6/3/0; atlas18 at least five forest gate not met. These realized counts supersede preliminary support estimates. Capture/acoustic never pooled.

## Primary conditional strict-species scores (physical AR/WL space)

CWM is two standardized axis contrast MSE, R radial component absolute error pp, B between-layer FD fraction absolute error pp, q MAE per species.

|Roster/method|Model|CWM|R|B|q|
|---|---|---:|---:|---:|---:|
|53 capture|Z|.154133|38.929013|7.590477|.189973|
|53 capture|S|.145820|30.580570|7.175903|.182030|
|53 capture|W|.146676|30.868815|7.381657|.171493|
|53 capture|WR|.137831|34.431853|7.156460|.172719|
|53 acoustic|Z|.138652|27.653003|2.827343|.157391|
|53 acoustic|S|.086339|25.686477|1.839909|.170108|
|53 acoustic|W|.185163|31.049062|1.887411|.166513|
|53 acoustic|WR|.185443|29.931792|1.999272|.166115|
|18 capture|Z|.159798|41.805054|10.311377|.170211|
|18 capture|K|.171500|40.908134|10.165889|.170150|
|18 capture|S|.217847|38.770293|9.862891|.184670|
|18 capture|W|.208707|37.612808|9.147413|.171023|
|18 capture|WR|.202272|38.240361|9.224690|.172698|
|18 capture|D|.154182|35.615216|8.726540|.150802|
|18 capture|DR|.155588|37.018218|8.558761|.149210|
|18 capture|WD|.168997|33.576982|9.050986|.155779|

W vs S CWM: 53 capture gain -.000856 (6/14), acoustic -.098824 (3/6), atlas18 +.009140 (5/10). WR vs W radial gain -3.563038 (5/14), +1.117270 (2/6; delete-one minimum negative), -.627552 (4/10). Neither primary gate passes any roster/method. Broad capture raw-share CWM W beats S and Z, but not main smoothed or cutoff10; do not select this sensitivity. Broad cutoff10 WR improves R vs W in 8/10 but not robustly vs Z. D vs S CWM gain .063665 (29.2%; 7/10; delete-one minimum .022804), D vs W .054525 (5/10), D vs Z .005616 (4/10, delete-one negative). Unknown genus D vs S .240125→.150197 (5/8), D vs Z .167908→.150197 (4/8), not majority. Skeletal-space CWM D .273994 worse than Z .242557. No robust universal mean-vector or radial prediction.

## Secondary magnitude signal (not promotion)

Atlas18 capture D vs Z B error 10.311377→8.726540 pp (15.37%, 9/10, delete-one gain min .951995), D vs S 9.862891→8.726540 (6/10, min .655745). D vs W 9.147413→8.726540, min -.102784: not robust additional B benefit over physical wings. Strict genus D vs Z 11.495834→10.667659 (7/8, min .324344). Raw q strict species 12.419852→10.467567 (9/10), genus 13.578557→12.775150 (7/8). Marginal-blind strict species D 8.864180 vs Z10.311377 (9/10), genus 10.605347 vs11.495834 (7/8); upper share MAE .214410; per-species q improvement only 3/10 and 2/8 respectively. Cutoff10 3 forests, D B 9.710569 vs Z12.201017, deletion range includes negative; not robust. Conditional D q MAE .170211→.150802 (6/10; passes pairwise descriptive gate), raw direction retained; no robust marginal-blind q prediction. Adding radial DR worsens D radial MAE; WD reduces it to33.576982 (7/10 vs D), secondary and not a frozen radial increment. B magnitude can be easier than signed CWM or within-layer dispersion; note B is nonnegative and uniform predicts zero, comparison to zero alone does not establish skill beyond a training-only nonzero functional-moment baseline. Prior conditional trait results not independent of current reused data.

## Reproducibility and decision
106913 production checks (max independent ridge normal-equation vs augmented least-squares difference 2.316e-14; max moment identity discrepancy 8.493e-13 pp). Independent readback from serialized species predictions checked source q, pair distances, functional scores and forest averages: 160448 numeric checks, max 1.504e-12. Reproducibility archive FD36W_functional_moment_transfer_20261205.zip SHA256 18acc555d3c8d206c01563865e947094e03b5f05a18382d91f0efc6010f6adcf; 16 manifest members, verified CRC/hash. Script SHA256 b86bd627cc5935e1d002e7db799bdde73db8217015c71ff1a5dabac63fbb31bd; receipt edfe0e4d3d20c4c8993bea8d4b8d196524e8fd235e8101ef06d22d6f6413f7b9; audit dcdd0f441b2003d7962e1a6557edf740eb1f25281e483b8e9082036c81013e93. ZIP delivered with all code/data/outputs. Local replay uses compact pinned inputs, not new source collection.

Do not add a radial coefficient or promote conditional B to calibrated vertical FD. Distinct next check before any promotion: compare B magnitude against training-only nonzero moment baselines and conditional random reassignment of predicted q, with fixed support and no outcome tuning; then stop this same-observation model family. Prefer independent species×layer×effort data for future external confirmation. No main/operational SDM changes.

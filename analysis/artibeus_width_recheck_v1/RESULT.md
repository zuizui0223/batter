# A. obscurus / A. fimbriatus and effort-corrected vertical niche width
2026-12-28; based on main #134 and PR137. **No new source-admissible full missing trait recovered; no canonical trait overwrite.** Reanalysis completed for acoustic-complete cases. Neither acoustic block alone nor acoustic block conditional on the full wing ratio is established as explaining native multilayer niche width.

## Source audit
- Rubio (2014), Annex 1 Table 1 (p. 73, PDF p. 87), [original thesis](https://www.iat.pr.gov.br/sites/agua-terra/arquivos_restritos/files/documento/2023-05/estruturacao_das_assembleias_de_morcegos_em_tres_locais_do_litoral_do_parana.pdf#page=87). A. obscurus n=49, third digit reported components 55.28 + 19.30 + 29.34 = 103.92 mm, fifth 56.63 + 13.07 + 15.15 = 84.85 mm, partial ratio 1.224750. Terminal FIII3 not measured/reported; cannot substitute partial ratio or legacy calibrated 1.3977 for complete ratio. A. fimbriatus n=16 partial ratio 1.248664; same measurement definition. The partial values were already available in repository, now rechecked against the primary table and retained as a distinct measurement. No claim of individual ratio from means.
- Stevens & Guest (2022), [open manuscript](https://par.nsf.gov/servlets/purl/10470646#page=23), Methods and Table 1 independently rechecked: 21 females + 15 males, four third-digit components and three fifth-digit components. Ratio of weighted component means 1.4248772535, agrees with existing overlay. Not a new missing value.
- A. obscurus inherited positive acoustic pair 68.88 kHz peak / 32.27 kHz bandwidth (functional table); nonestimated per DB, not independently audited to original recordings in this PR; source context for post-release calls in prior overlay not a replacement.
- A. fimbriatus has no admissible numeric peak/band. Portfors et al. (2000), [Table I](https://repositorio.unesp.br/bitstreams/888db8c5-579f-4ca9-b3d3-9d9274db6d3e/download#page=3), lists capture but no call values for target; 48–74 kHz belongs to D. rotundus. Distress recordings are not search calls. No congener substitution, midpoint as peak, or fabricated bandwidth. See source_audit.csv for primary/reference library leads and exclusions; this is bounded search, not evidence no measurement exists anywhere.
- Verified numeric component means in verified_target_measurements.csv. For further retrieval, AMNH MS-1334 spread-wing skin is a documented lead, but no calibrated suitably resolved image or measurements were recovered. Species-identified reference screening for A. fimbriatus must establish flight context and energy metric.

## Main analysis: effort-known capture, fruit guild
Three forests Paranapiacaba, Salto Morato, San Rafael; 22 available rows, 16 retained rows (10 species), 3 panel contrasts, 13 contrast dimensions. A. obscurus enters acoustic-only model in two forests; A. fimbriatus does not enter any acoustic model. Native ordinal height SD (width) and feasible variance spread (PR137; adjusted for geometrically possible variance given center and number of layers) rechecked from counts and relative effort. Joint additive log peak + log bandwidth vs same-row log mass-only model; panel x guild contrasts, species and shared-history variance, REML/GLS as in PR137. Partial R² conditional on mass (and panel contrasts) is in-sample not absolute explained variance. Three forests make estimates exploratory even when prior coverage gate passes. Inherited peak/band source quality remains heterogeneous. Phylogenetic variance ratio reaches zero; alternative mean20 and no-phylo results essentially identical, not evidence phylogeny irrelevant.

| Cohort/model | Forests / species / rows | SD width joint partial R² | Feasible spread joint partial R² |
|---|---:|---:|---:|
| Acoustic-complete + mass | 3 / 10 / 16 | .1180, conservative p=.7405, Holm=1 | .0441, p=.9026, Holm=1 |
| Matched full-wing + mass | 3 / 8 / 13 | .2224 | .1729 |
| Same matched sample without wing | 3 / 8 / 13 | .2048 | .1816 |
| Rubio partial ratio + mass | 3 / 7 / 13 | .1326 | .0504 |
| Both acoustic values from functional table | 3 / 7 / 13 | .1874 | .0715 |
| Alternative paired species-specific table where available | 3 / 10 / 16 | .0776 | .0616 |
| Only numerically quantified effort | 2 / 6 / 9 | .1655 | .0354 |
| Acoustic detection, aerial guild (separate) | 2 / 15 / 32 | .1294 | .0635 |

Only the first (two outcomes) is primary. Rows below 3-forest / 10-species gate show exploratory fitted values only (no valid inferential p). Smaller fitted models cannot reliably adjust for all traits or survive deletions. Alternative table named "measured_traits.csv (sister species)" is an inherited same-species record, not independently verified against source measurements; used only for sensitivity. Strict matching to db:functional PF/Band is a source-consistency check, not primary-source verification. No pooling across acoustic activity and capture rate. Width conditional on observed center and center²: partial R² .2961, deletion rank fails; no inference.

Primary width standardized slopes peak +.03255, band +.07387. Band slope positive in all single-forest and all single-species deletions for the compiled-pair cohort, but signs not robust to alternate source and observed center-conditioned analyses; p not significant. Forest deletion partial R² range .102–.260; species deletion .028–.331. Spread band slope +.11411; uncertainty remains large. All other coefficients, deletion fits and matched estimands in CSVs.

Leave-one-forest predictions only of held-out within-panel contrasts, no response used in fit, no held-out species random effects: SD width MSE decreased in 2/3 folds but equal-forest mean .011006 -> .011567 (+5.1% error); spread MSE worsened in 3/3, .062155 -> .064368 (+3.6%). Joint acoustic terms not validated as transferable. No inference regarding causation, absolute heights, detection-corrected abundance or ecological absence of association.

## Target profiles and next evidence
Known effort three-layer SD:
- SaltoMorato: obscurus 60/92/48 (width .3662); fimbriatus 26/64/35 (.3474); same panel, equivalent effort.
- San Rafael: obscurus 7/20/11/11 in four layers (.3306; equal-design assumption).
- Paranapiacaba: fimbriatus 7/3/4 (.4301).
A. fimbriatus is thus not interchangeable with obscurus; native profiles vary among forests, and at common Salto neither can serve as a substitute for missing traits. Complete full-wing target analysis stays 3 forests/8 species/13 profiles; recovery of both targets would raise it to 10 species/17 profiles without adding forests, which is not independent replication.

Reproduce with OPENBLAS_NUM_THREADS=1 python analysis/artibeus_width_recheck_v1/run.py followed by validate.py. Parent input paths/hashes in input_receipts.csv. Commit contains only analysis artifacts (no changed DB or imputation).

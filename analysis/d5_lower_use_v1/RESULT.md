# D5-only reanalysis and D5 segmentation (2026-12-28)
Plan frozen in 0c57b28553386ef04803a5fe56f11b8e3fb9164c; follow-up to #144. Public DB only, no new contact, imputation or canonical updates. **Relative D5 elongation is most consistently associated with lower-stratum capture share in nonfruit phyllostomids, not across all guilds. The within-guild nonfruit signal is tentative. Rubio component data suggest D5 phalanges versus partial D3 may underlie the opposing family-wide directions, but do not establish independent biomechanical functions.**

## Source coverage
- 210 exact same-source D5/FA pairs, 146 accepted species (133 without Rubio); 24 Rubio taxa, 11 overlapping, 13 added. 5 reviewed source labels; Roemer and Dietz range-derived rows excluded from this measured-pair analysis. Source-equal log aggregation; complete triplets on identical measured-pair eligibility retain 133 spp. Source-overlap differences are documented, not used to infer missing D3.
- Rubio 2014, Annex 1, measured species means: [public original PDF, p.87](https://www.iat.pr.gov.br/sites/agua-terra/arquivos_restritos/files/documento/2023-05/estruturacao_das_assembleias_de_morcegos_em_tres_locais_do_litoral_do_parana.pdf#page=87). Exact match of 24 taxa to tracked annex values (two explicit canonical Eptesicus->Neoeptesicus aliases), n, and D5=sum(M5,FI5,FII5), D3partial=sum(M3,FI3,FII3). D3partial is **not** full D3.
- A. obscurus (n=49), FA 57.24 mm, D5 84.85 mm (56.63+13.07+15.15), D5/FA 1.482355. A. fimbriatus (n=16), FA 67.45, D5 97.32 (64.77+14.37+18.18), D5/FA 1.442847. These contribute 16 and 4 forests in primary baseline, respectively. Missing full D3 and A. fimbriatus acoustic pair remain missing. Rubio-to-other source overlap differences are not negligible (e.g. C. perspicillata ~5.6% relative D5 longer).
- 402 planned model cells, 224 fitted, 883 coefficients. Reused validated #144 phylogenetic/species REML/GLS, panel-family-guild FE (or broad panel-family), equal forest weighting, fixed species blocks for context, >=10 records, >=4 forests, >=max(10,p+3) species. Intervals max(model, delete-forest, delete-species) SE, t df=min(nforest,nspecies)-1; deletion covariance ratios held fixed. Coefficients are **lower-share units per factor 1.10 in D5/FA**, holding size covariates constant (not probability predictions); context additionally per 1 SD PAVD. The linear model estimates contrasts between capture shares, not absolute height, flight performance, abundance or causation.

## Baseline (binary lower share)
| Cohort | Model | Forests/species/rows | D5, 95% approx. CI |
|---|---|---:|---:|
| Within guild all | FA primary | 24/41/200 | +.157 [-.163,.478] |
| Within guild all | FA+mass+acoustic+AR/WL | 24/23/157 | +.294 [-.130,.718] |
| Broad family | FA+mass+acoustic+AR/WL | 24/26/173 | +.261 [.039,.483] |
| Broad family, same 157 within-guild rows | FA+mass+acoustic+AR/WL | 24/23/157 | +.291 [.007,.576] |
| Fruit within guild | FA | 24/31/167 | -.042 [-.310,.227] |
| Nonfruit within guild | FA | 9/10/33 | +.257 [.009,.506] |
| Nonfruit within guild | FA+mass | 9/10/33 | +.406 [-.155,.967] |
| Nonfruit broad | FA | 11/12/42 | +.325 [.161,.490] |
| Nonfruit broad | FA+mass+audio | 9/11/37 | +.340 [.204,.476] |
| Nonfruit broad | FA+mass+geometry | 9/11/37 | +.332 [-.053,.717] |
| Nonfruit broad | FA+mass+audio+geometry | 9/11/37 | +.280 [.003,.556] |

Primary D5 static Holm p=.641, context p=.949. All others exploratory, not multiplicity-adjusted. Nonfruit fine-guild FA-only nominal p=.044, mass-only p=.083, FA+mass p=.134. Full fine-guild control support remains 6 forests/8 species; below gate. Broad nonfruit result persists with no Rubio, but cannot claim a statistical difference among guilds from separate intervals. No independent all-guild or fruit effect established. Same-row broad regrouping after full model again shows significance attenuation cannot be assigned solely to missingness.
 
## D3 and D5 in the same complete-triplet species
Broad family full 24 forests/24 species/155 rows: D5 without D3 +.288 [.033,.542]; with D3 +.494 [.252,.735], D3 -.289 [-.520,-.058]. These equal #144 effects after unit/direction conversion. Within guild same 140 rows, D5 +.505 [-.799,1.809], D3 -.404 [-1.228,.420]. Nonfruit broad 9 forests/10 species/36 rows FA+D3+D5: D5 +.300 [.113,.488]; D3 -.032 [-.267,.204]. This supports a specific candidate for D5 in nonfruit mixed guilds, not a proven within-guild separation. Cannot add full D3 for the newly admitted species.

## Rubio component distinction (single source, no full D3)
| Broad family, exact same component rows per adjustment | Forests/species/rows | M5/FA | F5sum/FA | partial D3/FA |
|---|---:|---:|---:|---:|
| FA | 23/15/118 | +.069 [-.186,.324] | +.196 [.085,.306] | -.233 [-.420,-.046] |
| FA+mass | 23/15/118 | +.035 [-.260,.331] | +.178 [.043,.312] | -.265 [-.446,-.084] |
| FA+mass+peak/band | 23/11/109 | +.069 [-.427,.565] | +.197 [.070,.324] | -.288 [-.562,-.014] |

F5sum=FI5+FII5. D5 phalanges and partial D3 signs/intervals persist across all three adjustments and all successful single-species/forest deletions. Without partial D3, corresponding F5sum coefficient is +.092 [-.181,.365] (FA model); total D5 with partial D3 +.322 [-.184,.829]. Conditional partial R² in FA component+partial D3 model M5=1.14%, F5sum=26.01%, partial D3=15.37%; overlap not additive, not a formal contrast. Trait VIF max 2.46 (FA only); mass+FA variants high body-size VIF. Within guild only 10 species/22 forests/97 rows (all fruit), F5sum +.123 [-.514,.759], partial D3 -.258 [-1.845,1.329]; Rubio nonfruit-only insufficient. Segment result therefore an intriguing family-level **exploratory division**, not a confirmed within-guild effect or flight mechanism. Cross-guild ecological composition may explain it.

## Forest structure response and effort-native width
Within-guild primary lower PAVD interaction D5=-.028 [-.941,.886] (13 forests/23 repeated species/107 rows); full +.219 [-.500,.939] (13/16/87). Upper30 primary-size sensitivity -.205 [-.462,.052], full -.049 [-.499,.402]. No stable environment-response association, even with new D5 samples. Capture strata are relative; not individual plasticity.
Native known-effort >=3-layer data (separate lower ordinal center, width, feasible spread) max 3 forests: 22 profiles/15 spp within-guild FA, 13/7 full. All 48 native cells fail prespecified coverage; no effort-corrected width conclusion. No new acoustic source for A. fimbriatus yet.

## Validation and next steps
Run with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1, then validate.py. Synthetic exact FE check, sign-complement check, verified input receipts, canonical pair and exact Rubio length sums, primary multiplicity and paired-row audit. All failed support cells retained in d5_coverage.csv.gz, no selective sign filtering. Results are overlapping reanalysis, not independent validation. Most informative next public data are full same-source segment-length table(s) from nonfruit phyllostomids and additional known-effort multilayer forests, rather than a further reconstructed ratio. 

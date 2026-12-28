# Separate functions of D3 and D5: static vertical position versus forest-structure response
2026-12-28. Main through #134; plan frozen before the new fits in commit c3df0ab51adf59226b56f971d86d94fd68dfcf96. Public canonical data only. This is a follow-up to #133, not a new independent replication; #140/#142 test dyad spacing rather than the within-species response. No contacts, new trait imputation or canonical DB changes.

**The opposite directions reappear for Phyllostomidae as a family, including whole-wing geometry and acoustic controls. The D5 negative relationship is the stronger broad exploratory candidate. Within feeding guild, independent effects of D3 or D5 are not established. Neither digit can yet be assigned a distinct forest-structure plasticity role.**

## 1. Data and methods
- 208 same-source complete D3/D5/forearm groups, 133 species, rebuilt from canonical measured records. D3/FA and D5/FA log ratios standardized across these direct species (SD 0.121912 and 0.130047 log units); forearm length and mass, peak/band, AR/WL log-scaled. AR/WL require nonestimated supporting records and measured/synthesis basis (494/481 species); inherited acoustic source quality heterogeneous; no claim source-uniform or individual-matched across traits. A. obscurus is missing full D3 in this source set; A. fimbriatus lacks the admissible acoustic pair. No new values assigned.
- Position = relative upper-layer share, both capture and activity observations kept separate; not absolute height. Panel x family x guild fixed effects (>=2 species per block); broad family model without guild conditioning is secondary. Phylogenetic/species REML/GLS and forest-equal total row weights. Repeated-species response: panel and species fixed effects, species/phylogenetic environment-slope covariance; prune nonrepeated species and one-species blocks iteratively. Upper 30–35 m PAVD and lower PAVD from frozen eligible GEDI landscapes. Native >=3-layer center, width and feasible spread derived from counts/effort; known-effort/design only.
- Approximate max(model, delete-forest, delete-species) SE, t with min(forests,species)-1 df; covariance ratios held in deletion. Gate >=4 forests, >=max(10,p+3) species, residual dimensions >=p+4. Primary Holm family 24 (two methods, static/upper/lower, four focal traits); missing tests remain in family. These are not exact significance tests of ecological mechanisms. D3/D5 effects below in upper-share units per 1 SD log relative length; interaction additionally per 1 SD environment. Linear contrasts not bounded probability predictions.

## 2. Baseline position: Phyllostomidae
| Cohort (capture) | Forests / species / profiles | D3 | D5 |
|---|---:|---:|---:|
| Broad family, skeleton + size | 24 / 36 / 181 | +.230 [-.014,.474] | -.423 [-.677,-.169] |
| Broad family, full | 24 / 24 / 155 | +.370 [.075,.665] | -.673 [-1.002,-.344] |
| Within-guild, skeleton + size | 24 / 34 / 166 | +.325 [-.073,.722] | -.333 [-1.109,.442] |
| Within-guild, full primary | 24 / 22 / 140 | +.517 [-.537,1.571] | -.689 [-2.469,1.090] |
| Broad regrouping of exactly those same 140 rows, full (post-fit) | 24 / 22 / 140 | +.582 [-.100,1.264] | -.863 [-1.294,-.431] |
| Within-guild, same 140, mass-only size (post-fit) | 24 / 22 / 140 | +.450 [-.336,1.237] | -.787 [-1.699,.125] |

Broad full unadjusted p=.01634 and .000314; AR -.270 [-.514,-.026]; peak -.133 [-.315,.049], band -.019 [-.318,.280]. Broad D3/D5 signs persist in each single forest/species omission, either size correction alone, no BDFFP and Castillo-only. Castillo source with component n>=3 (17 spp, 22 forests): D3 +.263 [-.182,.707], D5 -.590 [-1.008,-.172]. Strict >=20 records sensitivity broad D5 -.639 [-1.326,.048]; not uniformly significant across all restrictions. Broad matched regrouping retains D5 direction/interval even when the 15 additional records of the broad sample are excluded: attenuation of the D5 interval in within-guild analysis is not simply sample attrition. It may reflect between-guild contrasts, precision, and related biological structure; this is not a formal mediation or guild-effect test. No new primary P from this secondary model.

On the full broad cohort and same GLS covariance, removing D3 decreases conditional residual explanation by partial R² 9.06%, D5 14.00%, both 15.03%, acoustic block 3.41%, AR/WL block 5.07%. These overlap and are not additive; not tests of differences in importance. Within-guild corresponding values 4.79%, 5.29%, 7.70%, 1.00%, 2.47%. D5 is descriptive candidate, not statistically established stronger than D3. Direct ratio+extent is an exact change of coordinates; signed loss identical numerically.

Nonfruit broad pooled guilds post-fit (9 forests/10 species): D5 -.477 [-.700,-.254] with size and -.480 [-.817,-.142] with size+audio; D3 near zero. Adding geometry gives D5 -.459 [-1.507,.589]; full support below 11-species gate. Finer within-guild nonfruit comparisons retain only 8 species (6 forests); cannot test independent roles. This is consistent with #133's nonfruit mixed-guild result, not an independent validation.
 
## 3. Within-species forest response (not spacing)
Full matched within-guild Phyllostomidae: 13 forests, 15 repeated species, 74 rows, same support for upper and lower.
| Environment | D3 interaction | D5 interaction | peak | bandwidth |
|---|---:|---:|---:|---:|
| upper30 | +.180 [-.655,1.015] | +.104 [-2.553,2.762] | -.101 [-.795,.593] | -.014 [-.902,.874] |
| lower | +.433 [-.610,1.477] | -.331 [-1.915,1.253] | +.073 [-.676,.822] | +.419 [-1.367,2.206] |

Joint partial R² (digits/audio/AR+WL) 2.61%/3.46%/1.63% upper; 4.72%/3.01%/11.53% lower. D3 direction positive across each full-model deletion for both axes, but e.g. matched skeleton lower D3 -.168 and D5 +.327: no source/adjustment-stable functional division. D5 upper changes sign in omission and lower changes with geometry adjustment. Same full cohort dropping either FA or mass decreases VIF strongly but does not resolve the interactions. In aerial recordings complete context support 5 forests/4 species/10 rows; no inference. Aerial static (8 forests/12 species/25 profiles) shows audio partial R² 29.65% vs digit block 2.99%, but severe collinearity and broad intervals; no independent acoustic result established.
- Full static within-guild Phyllostomidae VIF max 95.19 (body size redundancy); upper 145.30, lower 532.29; acoustic static 200.12. In matched capture with one size control, VIF approx 9–15 for static/lower and <=8 for upper. Explicit post-fit diagnoses in effects/diagnostics; primary coefficients unchanged (compared pre- and post-diagnostic exact primary output). Wing loading/mass interpretation conditional; no aerodynamic performance inferred.
- All 16 estimable primary individual-effect p values Holm=1 (24 planned; 8 unavailable aerial context); all primary intervals include zero. Within-guild/full center estimate does not identify separate biomechanical roles.

### Exact matched position–response follow-up (post-fit)
After the primary results, compare the static model and both context models on the **identical 74 profiles, 13 forests, 15 species**. Different fixed-effect projections and fitted covariances mean these are descriptive conditional residual R² fractions, not a formal test of differences in predictive or biological effect.
| Same full rows | D3 alone | D5 alone | D3+D5 | peak+band | AR+WL |
|---|---:|---:|---:|---:|---:|
| Static position (full) | 4.72% | 0.81% | 5.16% | 0.15% | 1.05% |
| Upper30 response (full) | 2.33% | 0.23% | 2.61% | 3.46% | 1.63% |
| Lower PAVD response (full) | 3.96% | 0.71% | 4.72% | 3.01% | 11.53% |

Descriptive pattern persists through either one-size-variable model: acoustic block static 2.81–3.97% versus upper response 6.80–12.31%; geometry static 1.12–1.15% versus lower response 11.69–11.81%; digit block static 7.09–9.02% versus upper 2.92–3.78% / lower 3.43–3.64%. But relative D3 versus D5 unique contributions to static position change with size adjustment (full 4.72% vs .81%; FA-only 4.03% vs 7.48%; mass-only 3.30% vs 6.49%). This is not evidence that D3 and D5 carry separate ecological functions. Instead, an exploratory **block-level** division emerges: skeleton relates more to baseline position, audio to upper-density response, whole-wing geometry to lower-density response. All corresponding full intervals cross zero. No confirmatory test of the block contrasts, no individual-level response, no independence from #143's ratio-based analysis on overlapping data. This exact matched diagnostic removes trait-missingness sample shifts but not uncertainty from distinct estimands. See matched_position_response.csv, matched_position_effects.csv and matched_position_diagnostics.csv.

## 4. Transfer and multilayer
Matched 22-species capture Phyllostomidae fixed-effect within-panel contrast forest holdout (24 common folds): size-only MSE .04530, size+both digits .03246 (28.34% smaller; improved 18/24 folds), all controls+both digits .03653, same full controls without digits .05152. Full size/geometry/audio adjustment does not improve over parsimonious skeleton. In 17 forest+genus common assessable folds, size .05344, size+both digits .05124, full .33118; complex model unstable; ratio plus full controls .15157. Aerial full worse than no-digits on 8 forest folds (.07103 vs .02655); double holdout only two folds. No prospective external replication or independent height prediction.
Native effort-known captures: full static Phyllostomidae 3 forests/6 species/11 profiles; repeated context 3 forests/3 species/8 profiles. Aerial static 2 forests/10 species/27 profiles. All full and reduced native fits fail coverage; no width conclusion.

## 5. Interpretation and next public-data direction
The defensible biological result is a **relative allocation of wing skeleton to D3 vs D5 associated with vertical position in leaf-nosed bats**, not a universal aerodynamic mechanism. The strongest candidate is negative D5 in the broad family and nonfruit guild mixture. D3 reaches a positive broad coefficient in the full model but is less stable with specimen support and guild conditioning. Distinct structure-related response is not supported; upper and lower PAVD do not isolate individual maneuverability. The matched exploratory block-level allocation (digit length / upper audio / lower geometry) is a candidate for later verification, not established independent functions. Public-data enrichment should prioritize *repeated measured species with effort-known strata within the same guild* rather than two Artibeus missing values alone; independently documented flight context will be necessary for mechanism. Public-only constraint respected.

## Reproduction
Run from repo root:
```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python analysis/digit_functional_roles_v2/run.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python analysis/digit_functional_roles_v2/matched_position_response.py
python analysis/digit_functional_roles_v2/validate.py
python analysis/digit_functional_roles_v2/pack.py
(cd analysis/digit_functional_roles_v2 && sha256sum -c SHA256SUMS)
```
Large CSVs distributed gzip-compressed; run.py regenerates original uncompressed tables. Input receipts and frozen plan; exact source triplets, standardized direct traits, all coverage gates, coefficients, matched losses, VIF, deletion and holdout records. Post-fit same-row/one-size diagnostics explicitly labelled. Numerical code and output replay plus remote blob verification, not CI or independent ecological validation.

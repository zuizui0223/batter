# Polesia: native-scale support and synthetic observation-process resolution
2026-12-02 JST. **Empirical model STOP: Dryad download API returned HTTP 401; no nightly source records recovered.** Do not promote any new biological result. The original 2026-11-26 Polesia PAVD results (independent and partial pooling) remain unchanged.

## Completed environment gate
Pinned 160-cell candidate request, original measured GEDI ZIP and CSV verified; 142 GEDI-supported cells. Intersect with complete native six-quantile GVSM contexts: 142/142/125/125 cells for nested 1/2/5/10 km support, respectively. Final 125 candidate cells span 29 blocks at 25km and 13 at 50km. These are environmental support counts, not 125 recovered survey histories.

## Completed conditional oracle simulation
One synthetic site per eligible candidate cell; empirical R50 correlations retained. R50 correlations with 1km: 2km .88419, 5km .67612, 10km .44532. 32 scenario combinations: K=1/3/6/10 nights, baseline detection .25/.60, true O1/O10/D1/D10; site-use probability .5 at centered R50, effect log(2) per SD, 4,000 independent history simulations each. Oracle candidate distributions fitted to *expected* synthetic probabilities, not estimated from sampled observations. This is an idealized discrimination diagnostic, **not field evidence or achievable finite-sample power**.

At six nights:
| True process | Baseline detection | True process beats all wrong channels | True scale beats other scales within its channel | True candidate beats all alternatives |
|---|---:|---:|---:|---:|
| O1 | .25 | .89025 | .71425 | .68800 |
| O1 | .60 | .96900 | .75400 | .75075 |
| D1 | .25 | .98700 | .87825 | .87475 |
| D1 | .60 | .99900 | .90750 | .90725 |
| O10 | .25 | .86550 | .82025 | .76775 |
| O10 | .60 | .97625 | .87200 | .86800 |
| D10 | .25 | .95975 | .94325 | .92700 |
| D10 | .60 | .99850 | .97975 | .97950 |

Single-night O_g versus D_g is exactly observationally equivalent under the exchange of the site-use and detection logits: the marginal Bernoulli probability is psi*p. Numerically estimated KL is approximately 1e-15. The nonzero strict-win rates in the raw K=1 output are optimizer-tolerance noise and are **not** interpretable as identification. No retrospective adjustment to the raw result. With replicated idealized observations, scale discrimination can remain ambiguous even when process discrimination is relatively good, especially for 1km true site-use effects. The actual survey's heterogeneous detection, closure, confounding and parameter uncertainty remain untested.

## Custody
Source gate run 46834274574, artifact 15581612213, SHA256 9837ae69d968ea5633ef5f08523fbc061c0f3498087fefc666b0887aa100a565, downloaded archive SHA256 and ZIP CRC verified. Synthetic run 46834680106, artifact 15581886036, SHA256 e8b771f39c160eed792e622833fd6a83fa24b88218fb034ec4858e377dd74a45, downloaded archive SHA256 and CRC verified, internal status COMPLETE_SYNTHETIC, 32 scenarios. Full numerical outputs archived in SOURCE_GATE_RESULT.json and SYNTHETIC_SUMMARY.json. No raw animal observations committed. Main and frozen manuscripts unchanged.

## Blocker
Need original user-supplied `doi_10_5061_dryad_kd51c5bj3__v20251219.zip` (or exact nested species_occurence_activity.zip). Verify pinned member hash before freezing empirical repeated-history, multi-scale occupancy/detection test. Do not bypass 401 or substitute fabricated site histories.

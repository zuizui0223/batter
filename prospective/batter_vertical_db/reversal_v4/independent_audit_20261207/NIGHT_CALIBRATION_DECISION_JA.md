# 2026-12-07 夜・調査区単位の実測較正
## Decision
音響の補正後4種対の逆転は、独立した森林間の恒常的な順位差として採用しない。4対共通の P. kappleri の下層記録の96.6%が1夜1塔。捕獲における固定順位からの逸脱の集合レベルの信号は条件付きで残るが、捕獲の夜別過分散は未推定であり音響の値を流用しない。

## Exact sources
- Belarus, Erasmy et al. DOI 10.5061/dryad.cjsxksn6m: frozen v4 gzip blob fc1ab4139bc9a91da9512b01eb2c366438ef1af9, 388 detector-night rows. 8 stands, complete six-detector 49 stand-nights; closed canopy low/high only, 13 exact source codes of v4, 637 species-block rows, 90 positive, 249 activity intervals. Nominal paired effort; actual functioning minutes not verified.
- Nouragues, Gomes et al. DOI 10.5281/zenodo.4265167; paired-window archive produced by PR #104 other_axes/prepare.py from original annotations, blob f12c522c7c874d6a4f6547dbed089b05fd9eb203. 509 positive species-hour rows, 124 paired tower-hours, 2 towers, 9 dates, 17 tower-nights, 12 exact labels, 11,240 passes. Date is survey-night start per source prepare.py, not naive calendar date. All five focal pooled integer counts reproduce v4 exactly. These are the same source campaigns, not independent geographic replications.

## Executed
night_calibration.mjs uses source hashes, matched source strata, species-specific pooled h/(h+l) without pseudocount and whole-date bootstrap of both towers (10000, same dates across species, LCG seed 20261207). No individual identification. The JS analysis function was executed directly in the connector runtime; standalone Node CLI wrapper is committed but not separately executed in a local clone. night_calibration.json includes all species and leave-plot/date checks. Within plot x species, estimate a descriptive beta-binomial moment from positive-night counts (>=3 positive nights, total >=10, both layers positive) with pooled p. Q=sum((h-n*p)^2/(n*p*(1-p))), conditional independent-count reference Q0=N*(k-1)/(N-1); approximate beta-binomial coefficient B=sum((1-n/N)*(n-1)); rho=max(0,(sum Q-sum Q0)/sum B). It estimates heterogeneity in layer activity across nights, not a known pure detection ICC. Belarus four informative groups rho=.07534 (leave plot .0373-.4714; leave night .0373-.1307); Nouragues eight groups rho=.47538 (leave tower .4590-.5935; leave date .2833-.5371). Small support, different activity units. Do not extrapolate to other forests or capture.
  
Whole-date bootstrap variance of pooled p divided by nominal binomial variance p(1-p)/N gives design effect; n_eff=min(N,N/design_effect); equivalent aggregate rho=max(0,(design_effect-1)/(N-1)). It is a variance-equivalent descriptive count, not number of independent individuals, and undefined for observed p=0 or 1. P. kappleri N=1309, H=1072, L=237, design effect 213.47, n_eff=6.13, aggregate rho=.16244. 95% percentile p interval .47747-1. S. bilineata 3468 records, n_eff=60.19. Date bootstrap assumes exchangeable dates; temporal dependence could invalidate its interval interpretation. No extrapolation of date-level rho to pooled panels.
  
## Focal evidence (P. kappleri minus partner; percentage points)
| partner | all | 95% date bootstrap | omit 2018-04-12 |
|---|---:|---:|---:|
| Cormura brevirostris | -16.64 | [-49.01,+0.78] | -0.29 |
| Peropteryx macrotis | -18.11 | [-52.25,0] | -0.75 |
| Saccopteryx bilineata | -7.49 | [-37.75,+13.22] | +7.08 |
| Saccopteryx leptura | -17.77 | [-52.00,+0.17] | -0.39 |

229/237 low detections occurred 2018-04-12 at green tower, and all 237 low detections at green. Red has 43 upper, zero lower detections of the focal species; red support is weak. This may be transient biological behavior, repeated passes by a small number of bats, detector/identification effects or their combination; not proof of measurement artifact. Excluding the night is a diagnostic, not an exclusion rule. Original BDFFP opposite direction is still aggregated, so no two-source cluster-calibrated reversal test. No capture calibration.

## Source expansion
- BDFFP Yoh et al. DOI 10.5061/dryad.0vt4b8h2d clean file includes Location, Transect, Distance, Season, Habitat, Species, count (164 sample points, three nights per detector deployment); 2024 archive includes original CSV. Same existing acoustic campaign, not new independent forest; finer within-study blocks are useful. Current repo source bdffp.csv only aggregated by habitat and layer. Dryad archive not retrieved this turn; title-only Library search for earlier zip returned no results; container public download failed DNS.
- Silva et al. 2020 DOI 10.3390/d12020067 capture study: 17 sites, 191 nights, 3077 individuals, 4 strata. Published supplement contains fitted models and plots, not the individual capture-by-plot-night table (https://www.mdpi.com/1424-2818/12/2/67). Same BDFFP landscape, historical overlap not certified. No raw counts added.
- Supi et al. 2026 DOI 10.1002/oik.11609, data DOI 10.5061/dryad.m905qfvg5: Salto Morato Natural Reserve already present in v4. Fecal interaction counts are not complete capture denominators. Raw files not obtained; no new independent site.
- French 42-site study DOI 10.1038/s41598-021-89660-z used two different detector types at the two heights; original layer-by-species site table not retrieved and detector type confounded with height. No addition.
- Catuaba candidate remains quarantined for inconsistent upper effort, and no confirmed new independent capture night-by-layer archive this turn.

Next analysis should require a source of paired capture net-nights (species, site/plot, date, height, first vs recapture, net effort per layer), or a source with identifiable plot-level totals and matched effort. Evaluate with study holdout and within-study shared block simulations, not nominal individual pass counts. Keep the existing fixed-rank conditional capture result and genuine ecological reversal hypothesis distinct.

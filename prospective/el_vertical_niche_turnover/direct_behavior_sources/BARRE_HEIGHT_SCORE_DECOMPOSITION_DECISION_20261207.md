# Height allocation versus within-height feeding-buzz index differences
2026-12-07 JST. **COMPLETE_EXPLORATORY; negative within-band contrast across sensitivities, uncertain at survey-date level.** New endpoint on public Barré et al. (2024) archive DOI 10.5281/zenodo.10149959, article DOI 10.1111/1365-2664.14555. Original overall solar/control finding is known, not a novel treatment-effect claim. No earlier successful model refitted.

## Provenance
Source intake commit 298377978b880bc19ebdc5b19aa80eb09d5fea6d, successful run 47736022146, artifact 16023637105. ZIP SHA256 3e2476e5be60cde7370da6094067ad52792e49d9bb2a6ff7c0b76a8c010e9636, CRC PASS. Public CSV MD5 60ce63b79fd8a5b9bc4771997de97839 and SHA256 5425b39d4c36184567ec22b38a871ee27a7cf02834e021de4da82f6d0f065cdf. 15346 positions, 1319 trajectories, 29 site labels, 17 taxon labels. Article counts differ (15273,1317); no claim to exact article analysis roster. 10192 valid point scores, 1301 valid trajectory averages, 1292 valid means with >=3 positions. No duplicate rows. Mean reconstruction error 4.783e-10. 999 and #NOMBRE! not treated as observations. z is array-coordinate height, not independently verified AGL. Trajectory mean classifier score is not actual feeding success or calibrated probability; track fragments not known unique individuals.

## New decomposition
Local pre-score protocol SHA256 b141613be2ed51ff972a0f33b1484e97a21b95a2b99260de1b27e8f9dd58044d. Exact same date + literal site-pair code and taxon; no guessed site correspondence. Minimum5 tracks/arm, >=3 positions/track, pooled median-z cut, >=2 tracks in each arm of retained bands, >=2 bands, >=80% coverage per arm. Equal taxa within pair, equal pairs within date, equal dates. Primary 12 pair-taxon groups, 8 pairs, 4 taxon labels, 6 dates, 596 trajectories. Difference raw = redistribution sum((pT-pC)(mT+mC)/2) + within sum((mT-mC)(pT+pC)/2). 
| Setting | Within-band contrast |
|---|---:|
| Primary two bands | -.0061150030 |
| Tertiles | -.0045528552 |
| Quartiles | -.0048922495 |
| min10 | -.0069873001 |
| min5 positions | -.0070871758 |
| median imprecision <=2m | -.0039282226 |
| height from score-known positions only | -.0071666882 |

Primary C .0290664677, T .0228136974, raw -.0062527704, redistribution -.0001377674. Within is 97.8% of signed aggregate contrast, not causal proportion or mean of per-group percentages. Continuous-height matching (maximum cardinality then minimum height distance): .5m 155 pairs difference -.0036174006 (average absolute height difference .073608m); 1m 164 pairs -.0071106008 (.120275m). With additional radial-distance caliper2m (not equal horizontal position): 149/155 pairs, -.0042866135/-.0053130649. All four matches cover 12 primary groups, 6 dates; no independent replication. 4/6 primary dates negative; all date omissions negative. 9999 fixed-date bootstrap interval [-.0135208975,.0008627377], 64 exact sign-flip references lower .109375/two-sided .21875, not causal randomization test. Uncertainty includes zero. Direction and magnitude provide suggestive local evidence, not a general effect. Descriptive rank/score-weighted trajectory-height outputs retained; whole-track means cannot locate individual feeding events.

## Numerical verification and archive
Local delivered archive bat_behavior_height_20261207.zip SHA256 b97ac99fa9127941871158fc40fee92082301e55dd692cb2b706a0ef2705a810, 580861 bytes, 19 members, CRC and manifest checks pass. Manifest 24c266de1c71dcc574f98af0c86efa01e08a8c91b6abfca5b084198a374596ab. run.py db3e2881b3c356736057d64858f1be191769314a83f5e499f2aeeb2f018bb520; verify.py f0257d220ae3122a60368d08e6ded3be505fb193af0215d3e70d604e6c42e207. Independent standard-library replay of raw source, all 65 decomposition groups,149 band rows,92 support rows,48 matching cardinalities via augmenting paths, and sign-flip rank; 2589 checks, max discrepancy 4.44e-16. Minimum-cost assignment score itself and bootstrap not independently regenerated. Parser sentinel and pandas transpose attribute/column collision corrected without changing fixed roster/estimand. Full runnable package local; this remote document is a decision receipt, not archive upload.

Hermans DOI 10.34894/CHW0HB 9 restricted files, metadata only. Nagy et al. DOI 10.6084/m9.figshare.31112509 5 workbook metadata recovered; intake code used incorrect downloadUrl field, no file download attempted after that KeyError. Not an access-denial finding. No biological comparison from these sources. Main unchanged.

## Implications
The observed use of height and feeding-related score are distinct endpoints. Existing mapped environmental heterogeneity and bat use bridge remain unconfirmed. Do not turn this solar-array local decomposition into forest mechanism, causal panel effect, feeding-success estimate, or validated 3D SDM. Future genuine bridge requires independent paired habitat/behavior observations (vegetation structure and feeding measures), not more retuning of older proxy models.
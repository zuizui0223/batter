# V48 decision — adding recorded acoustic dispersion worsens genus-held-out response prediction

Protocol 686a87411b3388ca8430c0cfeb2ea58b3717cb45, implementation c39470ee204a6b4c1d541940f96437147ef22a5d. First launcher 454e1b02647e0c6563574138fcb68fa029a18ba5 stopped before job creation (run 46317404878). Reconstructed successful V47 launcher 6ebc93630566c480dac87321d379c177d09b185e; run [46317445376](https://github.com/zuizui0223/batter/actions/runs/46317445376), job 141517478520, success. Authoritative artifact 15332059783, 8143 bytes, ZIP SHA256 3625f205f455a2a700a4739a26d68b38729041b5a474b5fd14db9888e884952a, CRC and SHA verified locally. Member macro_fd_v48_result.json 13001 bytes SHA256 5eabb7d58dc5411a67d03727977f866488533754385f282ece3e30b7d772659c; macro_fd_v48_scores.csv 17311 bytes SHA256 e9774a672cee08a4e3cb477d0af8f84277141324bcfa384b174402c4d511b5b5. Independently recomputed all six-model MSEs from 168 prediction rows, equal genus weights; agree with JSON. No main merge.

NA support: 9 of the original 19 BatAMP taxa exactly match V47's 40 labels via source Supplement S4, 7 genera; below >=12 frozen species gate. No NA dispersion fit. Table S4 https://discovery.ucl.ac.uk/id/eprint/1475252/2/Zamoraetal_SI_24022016.pdf; web text recovered, visual screenshot retrieval failed (cache miss). Nine matched codes and names archived; no alias resolution. Not a negative biological result.

EU: original 14 species/7 genera, same 28,284 pair comparisons, R50 slopes and archived covariance matrices, 20 phylogenetic trees. All six input hashes match pinned archive, replay old P/W/WA MSE max abs 3.13e-10 (spatial), 1.58e-8 (provider). Direct quadrature max prediction discrepancies coarse/fine 1.27e-5/3.00e-5, within 1e-4 gate. Single source Vigie-Chiro free-flight mean and SD for both traits, all 14 species, exact taxonomy, reported call counts not independent N. Replacing previous across-reference medians changes only N. leisleri and P. nathusii. Peak CV 3.61–22.70%; duration CV 53.80–176.85%. Log peak CV and log duration CV Pearson r=.0104; mean-CV association can reflect recorded distributions and measurement context.

| Model | Spatial MSE | Provider MSE |
|---|---:|---:|
| Zero | .008070893117 | .008070893117 |
| P phylogeny | .007454851388 | .007613004135 |
| W wing + phylogeny | .009793650045 | .010201821417 |
| WA plus same-source mean peak and duration | .003649823001 | .004088257862 |
| WAV plus both log CV | .005434987274 | .005438938338 |
| WAV_duration (duration CV only) | .004501661845 | .005856200958 |

WA reduces W error 62.73% / 59.93%, a source-consistency sensitivity of prior mean-trait result, not independent evidence. WAV increases WA error 48.91% / 33.04%, only 2/7 genera improve each (Eptesicus and Rhinolophus). Delete-one-genus scoring gain always negative [-.00232259,-.00095439] / [-.00204142,-.00041759]. Dropping Plecotus and Rhinolophus from scoring only leaves negative gains -.00165958 / -.00179914. Duration CV only increases error 23.34% / 43.24%. Both schemes fail the frozen WAV incremental gate; no tuning. WAV still beats W/P/zero due to mean traits; do not conflate with incremental dispersion benefit. 

Limits: predictors are descriptive dispersion of recorded calls, not individual plasticity, independent precision of species means, or full distribution-valued SDM. Response is the relative recorded-label slope per +.1 R50 (ratio of mapped mean RH50 and RH98 at 1 km), not actual occupancy, flight height, causal response or detection correction. Alternative covariance schemes reuse the same observations, held-genus response estimates derived jointly in the first stage. Not a new region transfer or independent replication.

Decision: close the extra CV predictor hypothesis for this roster; V47 file-holdout measurement-density gain does not imply ecological transfer gain. Do not use V47 dispersion as mean uncertainty or append further covariates to rescue this test. Prioritize broad-scale environmental structural-response prediction that can explicitly allow context-dependent species slopes and assess out-of-region transfer (rather than another small regional trait fit). Need independent support and estimand freeze before ecological testing. No main changes.

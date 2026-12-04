# FD32 — forest structure and recorded functional allocation: context gate fails
Protocol frozen at 63c75ffda51a87cafdebf76bbc80cfa79b4fed9e. Run [47417154834](https://github.com/zuizui0223/batter/actions/runs/47417154834), job 145335796689, artifact [15884786790](https://github.com/zuizui0223/batter/actions/runs/47417154834/artifacts/15884786790), digest sha256:be8a9341864dd6a620785fd695408a8e2b4a97577dd59d165bccd9d99abe512a (Actions metadata). Completed 17631 arithmetic/source checks, maximum discrepancy 4.99104091389313e-11; 10206 held-cell prediction rows and 408 support rows. Existing FD31B outcomes replayed; original GEDI archive hashes and exact geometry verified. The 17 source–forest combinations include four overlapping-source capture forests, not 17 independent forests.

## Support and prediction
B4 capture: 8 distinct South American forests with coarse support, 7 with exact 12 km native profiles (Catuaba missing at native grain). Acoustic: only Aargau and Bavarian pass both grains; Thayatal has three native profiles in coarse cell and no exact native profile; Apennines and Greensboro lack pinned coordinates. Acoustic region-specific prediction stops before fitting. No nearest cell replacement; no pooling methods. Capture primary FAT146, cutoff >=5 events, >=3 matched taxa, raw recorded share, ridge 1. M0 held-training mean; M1 adds observed richness, record count and exact null fraction; M2 M1 + log RH98, log1p density index, relative foliage center; M3 structure only. Errors are held-cell MSE (pp squared), equal spatial cells.

| Domain | Coarse M1 | Coarse M2 | Native M1 | Native M2 |
|---|---:|---:|---:|---:|
| Flight | 10.012 | 9.692 | 5.431 | 8.701 |
| Acoustic | 85.341 | 36.770 | 100.605 | 131.618 |
| I3 | 32.234 | 53.096 | 8.796 | 24.731 |
| A−F | 51.880 | 35.039 | 96.697 | 174.046 |

I3 M2 loses to M1 at both grains, 2/8 and 0/7 held cells improved; loses to M0 (20.602 and 17.291). Acoustic M2 improves coarse (6/8, also better than M0) but worsens native (3/7). Jeffreys smoothing reproduces the same direction reversal. M3 structure-only loses to M0 for acoustic, flight, I3 and A−F at both grains. Both frozen gates false. The two grains have different admitted forests, so the grain difference is not identified independently of cohort change; FD32B fixes the common forest set as a post-outcome diagnostic.

## Descriptive signal, not promotion
Acoustic excess vs archived relative foliage center Spearman .524 coarse / .536 native; deletion ranges .286–.643 and .371–.657, same rank result after smoothing. A−F also positive .476/.321, but I3 −.167/+.250. Relative center is a ratio of archived foliage center to RH98, not directly measured within-canopy foliage fraction or habitat openness. Eight/six-seven landscapes and reused observations, no independent field measurement, no inference of causal effect or broad environmental transfer. Predictor correlations, method-specific detection and unmatched survey/satellite periods remain. M1 uses outcome-adjacent observation summaries; comparison is conditional, not a pre-observation SDM. Fold-specific slopes saved in prediction artifact (not interpreted as stable independent coefficient estimates). FD32 does not validate FD26–29 or actual forest-loss response. Main unchanged.

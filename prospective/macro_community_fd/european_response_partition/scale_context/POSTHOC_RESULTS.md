# Verification: spatial-context information is not only coast attrition or zero coarse-grid differences

Completed 2026-12-02, [post hoc Actions run 46821524296](https://github.com/zuizui0223/batter/actions/runs/46821524296). The fixed six-grain primary result [run 46821074090](https://github.com/zuizui0223/batter/actions/runs/46821074090) was known before these added diagnostics. The previous full scores were refitted and reproduced with maximum difference **5.44×10⁻¹⁵**. The original all-six support and observation pair sampler were unchanged.

## 1. Geographic support selection

The six-grain primary was based on 6,970 pairs because coastal and model-domain cells must have complete profiles out to 50 km. Refit the same model ladder at two shorter sets of scales with no subsequent tuning and with identical original pairs within each row. Baseline is constant **within a row** and includes local climate/landcover/terrain/forest height/GEDI controls plus coarse scalar RH98 at all other scales in that row. Absolute gains across rows cannot be treated as identical estimands.

| Matched environmental scales | Pairs | Outer blocks | R1−B | R2−B | R5−B | R10−B | R25−B |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1/2/5/10/25/50 km (original, primary) | 6,970 | 39 | +0.003421 | +0.004093 | +0.000129 | −0.001665 | −0.000474 |
| 1/2/5/10/25 km (post hoc) | 12,245 | 45 | +0.008657 | +0.006147 | −0.000027 | +0.000289 | +0.000021 |
| 1/2/5/10 km (post hoc) | 25,410 | 46 | +0.007318 | +0.005880 | −0.000090 | −0.001243 | — |

On 25,410 pairs, R1 beat R5 by **+0.007408 nats/pair**, and R10 by **+0.008562**, each positive in 5/5 block folds. Conditional block-bootstrap 95% ranges were [+0.003467, +0.011982] and [+0.004679, +0.012908]. On 12,245 pairs R1 beat R5 by +0.008684 and R25 by +0.008635, positive in 5/5 folds; ranges [+0.004284, +0.013656] and [+0.003879, +0.014072]. R1−R2 was positive by +0.001439 on 25,410 pairs and +0.002509 on 12,245, but both 95% bootstrap ranges included zero.

The 1–2 km versus 5+ km pattern persisted with nearly **90% of the original 28,284 comparisons** and 46 of the original 48 outer blocks. This reduces concern that the original 50-km coastal-support restriction alone created the pattern. It does not independently replicate the biological association or identify a true threshold.

## 2. Remove within-coarse-cell test comparisons without refitting

After training all candidate models on the original 6,970 pairs, evaluate their already-fixed predictions only on pairs whose recorded 1-km endpoint sites occupy **different** cells at the named coarse grain. Each grain has its own retained test subset; this is a post hoc diagnostic, not a common evaluation sample across grains. Test weights are rebalanced across original outer blocks and source/year/species-pair groups, but the models are *not* refitted.

| Coarse contextual grain | Between-coarse-cell test pairs | Outer blocks | R1−Rgrain, nats/pair | Conditional 95% block range |
|---|---:|---:|---:|---|
| 2 km | 6,785 | 37 | −0.000923 | [−0.004102, +0.002233] |
| 5 km | 6,432 | 38 | **+0.004189** | **[+0.000455, +0.008207]** |
| 10 km | 5,639 | 36 | **+0.005750** | **[+0.001099, +0.010683]** |
| 25 km | 3,269 | 32 | +0.004370 | [−0.000123, +0.009635] |
| 50 km | 2,747 | 28 | +0.000536 | [−0.009264, +0.008361] |

At 5/10 km, 1-km structure still outperforms the coarsened profile even when two sites have distinct coarse R50 predictors. Averaging the landscape profile changes the predictor values beyond simply setting within-cell contrasts to zero. At 25/50 km the retained sample is smaller and uncertainty does not establish a difference. All scales retain >=20 outer blocks and >=4 blocks in each original fold under the diagnostic.

## Evidence limits and interpretation

The robust **statistical** finding is a decline in recorded-species-label discrimination when the GVSM predicted vegetation return-height profile is spatially averaged from 1/2 km out to 5/10 km on a fixed European archive. The model cannot distinguish actual bat perceptual ranges, foraging travel distances, local resource abundance, detector biases, and relative height versus forest heterogeneity or occupancy. It is not a voxelized distribution model, direct behavioral mechanism test or independent new geographic replication. Apparent failure of coarse predictors partly results from environmental averaging, and conditional score intervals are descriptive within the original archive.

Artifacts: primary [15574633908](https://github.com/zuizui0223/batter/actions/runs/46821074090/artifacts/15574633908), SHA256 `037062835225029201209b9992318df80fc6aaffa80d10eeaf56cc38aa170d9e`; post hoc [15576061015](https://github.com/zuizui0223/batter/actions/runs/46821524296/artifacts/15576061015), SHA256 `7f928d4cdee11ef136e01ffceb6d98b5aeabb7da11bca9437d51289a5742d7cc`. Both ZIPs were independently checked for SHA256 agreement and ZIP CRC. All fit, fold, category and contrast summaries are durably preserved in [SCORE_LEDGER.json](SCORE_LEDGER.json), including inputs' provenance and run IDs.

No main branch, frozen paper, or submission changes. The next truly independent test requires new survey providers/geography and compatible full-native profiles at multiple grains, or a detection-corrected/altitude-resolved biological response rather than adding more post hoc cuts to the same 14-species source.

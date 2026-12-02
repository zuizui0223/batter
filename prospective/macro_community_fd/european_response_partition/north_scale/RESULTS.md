# Archive-disjoint northern profile-scale test (separate support)

Date: 2026-12-02. On the pre-existing ten-species northern sample with source and 200km block disjointness from the original southern archive, original 47,741 composite bat-label pairs, the full 1/2/5/10/25/50km support failed the frozen fold and species gate: only 8,416 pairs and 21 blocks survived, two folds contained only 3 blocks and one training fold contained 9/10 species.

The fixed next support rung, **1/2/5/10/25km**, admitted 16,731 pairs, 25 independent geographical blocks (fold 6/6/4/4/5), 10 species, 13 providers. It retained 983 unique source endpoint cells. One-km R50 replay max absolute difference 1.09×10⁻¹², and RH98 source replay max 5.29×10⁻¹¹ m. The six raster source windows were recomputed via native-pixel area-weighted GVSM quantiles. All are northern predictions **outside the GVSM vegetation model training latitude**, not independent observations of structural fidelity.

| Context scale | Gain vs same no-R50 baseline, nats per paired-label comparison | Positive geographical folds |
|---|---:|---:|
| 1km | +0.001638 | 3/5 |
| 2km | −0.004522 | 3/5 |
| 5km | −0.001487 | 1/5 |
| 10km | −0.002581 | 1/5 |
| 25km | −0.007495 | 0/5 |

On this **particular** supported geography, 1km was better than 25km by +0.009133 nats/pair (4/5 folds, 15/25 blocks; 9,999-block-resample conditional interval [+0.000300,+0.019629]). The 1km vs 5km and 1km vs 10km differences were positive (+0.00313 and +0.00422) but their conditional intervals contained zero. The 1km vs 2km difference was +0.00616, interval [−0.00008,+0.01286]. Do not describe this as universal northern 1km superiority.

The predeclared 1/2/5/10km rung had 29,250 pairs, 27 blocks and 15 providers. Its scores were subsequently estimated in the separately frozen [same-ten-species south/north test](../matched10_scale/RESULTS.md), which found no robust northern 1km-vs-5/10km advantage. Those analyses differ by eligible row support and baseline height covariates and must not be pooled or cherry-picked.

Frozen code and source: [DESIGN](DESIGN.md), [run](run.py). Executed [GitHub Action 46823354926](https://github.com/zuizui0223/batter/actions/runs/46823354926). Verified artifact ID 15576143286, downloaded ZIP SHA-256 `a9843623398fd870f64b30cb100e6de4db2345cc6ab7e391d10031ef0f97825d`, ZIP CRC success, internal status COMPLETE. No 3D SDM/actual altitude inference, no main merge or manuscript modification.

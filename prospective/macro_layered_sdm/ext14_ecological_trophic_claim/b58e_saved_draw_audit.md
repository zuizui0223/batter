# EXT14 source receipt: B58E saved uncertainty and overlap boundary

## Finding

**The original B58E component joint-bootstrap draws were generated in memory but were not saved.** No paired draw readout can be performed from the recovered artifact. The source-grounded EXT14 continuation is to correct the earlier interpretation using preserved point estimates, marginal intervals, regional patterns, support and the exact four-component allocation. No model, bootstrap, null, p-value or confidence interval was generated for this receipt.

Macro source pin: `prospective/macro-foliage-richness-20261206`, head `27b663fd5e778f69f5cac87511215fcebe20dc92`. The latest reviewed work is B60F's completed synthesis of B60C–E prediction results, not a new B58E diet-allocation contrast. Its [protocol](https://github.com/zuizui0223/batter/blob/27b663fd5e778f69f5cac87511215fcebe20dc92/prospective/macro_layered_sdm/STAGE_B60F_RESOURCE_PREDICTION_SYNTHESIS_PROTOCOL.md) adds no new endpoint, test or interval.

## Original artifact and sidecar check

Successful B58E run [47607681357](https://github.com/zuizui0223/batter/actions/runs/47607681357), job `145949935850`, executed commit `25fbcc95b37a06d46eba61531d05824dc25ed301`. Artifact `15970036152` is the local `inputs/b58e_original.zip`: **50,037 bytes**, SHA256 `21239b35813c27bc69813f263398b0e9f650f85fe17e262db934feb6471e4465`. The original bytes, SHA256 and ZIP CRC pass. All four members were inspected:

| Member | Bytes | SHA256 |
|---|---:|---|
| `diet_only.json` | 15,876 | `b07a49e44630c9f0e624127ff5d2b32a033f83c8a5cdc87dcd20c035ed962399` |
| `result.json` | 40,750 | `c9e35dee30ffe147a6a540b6bab91e0521212e8016667d5c0d28af2965bf7cfb` |
| `plant_family_null.csv` | 41,422 | `9f51c4c0e1a793edd01f0d0b5109e35c3ab13b7bbd5a2b5e2ed80d0480ce3d27` |
| `plant_genus_null.csv` | 42,293 | `234bc6c023e837bd5d8e461c2fecd0bb07fb166e79be42c895a70b1aca5ee0fe` |

The two JSON files agree on the diet-allocation and conditional-plant summaries. Each null CSV contains 1,999 rows of one column, `plant_residual`. These are whole-diet-vector **label-permutation residuals for the conditional plant CWM**, not spatial bootstrap replicates of plant/invertebrate/vertebrate/unknown allocations. The JSON name `plant_joint` describes the Ar/non-Ar × family partition; it is not a joint-draw container.

The [executed B58E code](https://github.com/zuizui0223/batter/blob/25fbcc95b37a06d46eba61531d05824dc25ed301/prospective/macro_layered_sdm/stage_b58e_diet_habitat.py), Git blob `cd455e83afba854f29e128b330420610ba6965e6`, matches the reviewed latest code. It imports the exact [B58D helper](https://github.com/zuizui0223/batter/blob/25fbcc95b37a06d46eba61531d05824dc25ed301/prospective/macro_layered_sdm/stage_b58d_lineage_diet_traits.py), blob `44abc8c0dbb4956d762ba63d2ff9b9318eb298b8`. `slopes_boot` returns the shared component draws in memory; `pack_regions` averages same-index regional draws, extracts marginal quantiles and returns only `regions`, `mean` and `omit_region`. It neither returns nor saves the draw matrix. The successful upload log confirms **four files**, exactly matching the four write paths and recovered ZIP members.

The first failed run [47607604906](https://github.com/zuizui0223/batter/actions/runs/47607604906), job `145949690475`, was also checked via its executed code and decoded log. Its source blob is `8e4672a2fc4cc5561050e0f61cfaf0a7f33827d0`; it reached only the two null-CSV write paths before the AfroBaT error. Its log confirms **two files** uploaded. The partial artifact is `15968789911`, 37,765 bytes, metadata/log SHA256 `886a23d1af23cc7f2c2b103041ce2aa73a29195d5efb65a48f7edfdd94ed3b5a`; its ZIP bytes were not downloaded. The reviewed macro tree has no B58E bootstrap sidecar, and the current workspace filename search found only the recovered original archive. These checks cover the named runs, source tree and workspace, not unregistered external storage.

## Exact response being allocated

Let $I_{cs}$ be the original mapped range membership, $S_c=\sum_s I_{cs}$ the full mapped richness and $d_{sg}$ the normalized reported diet fraction for component $g$. Complete diet triples exist for 1,035 of the 1,141 source taxa. For the same 3,774 primary cells and six regions:

$$
Y_c=\log(1+S_c),\qquad
\alpha_c=\begin{cases}\log(1+S_c)/S_c&S_c>0\\0&S_c=0.\end{cases}
$$

$$
Y_{cg}=\alpha_c\sum_{s\in K}I_{cs}d_{sg},\qquad
Y_{cU}=\alpha_c\sum_{s\notin K}I_{cs}.
$$

Here $g$ is plant, vertebrate or invertebrate and $K$ is the complete-diet roster. Their sum plus unknown is exactly the full log-richness response. Each allocation coefficient uses the **same total-response SD** within its region/draw and the identical original environment design and weights. The additive coefficients are therefore contributions to the total log-richness coefficient. They are not independently standardized guild-count effects, direct abundance changes or observed biological replacement. Unknown is an explicit fourth component, not inferred insect diet. See the [B58E protocol](https://github.com/zuizui0223/batter/blob/27b663fd5e778f69f5cac87511215fcebe20dc92/prospective/macro_layered_sdm/STAGE_B58E_RESOURCE_HABITAT_PROTOCOL.md).

## What the saved results do and do not establish

| Preserved full-support component | Point coefficient | Saved marginal 95% percentile interval |
|---|---:|---:|
| Total | +0.1525309213 | [−0.3463465733, +0.4948501500] |
| Plant | +0.1949353589 | [−0.0101815725, +0.3276706743] |
| Invertebrate | −0.1849905692 | [−0.7282632621, +0.2527430023] |
| Vertebrate | −0.0181174108 | [−0.0545420946, +0.0181848008] |
| Unknown | +0.1607035424 | [−0.0138790137, +0.3616461769] |

These values are copied from the recovered `result.json`, not newly estimated. All five intervals contain zero. The plant and invertebrate **point estimates** oppose each other, but neither their simultaneous directions nor uncertainty in their paired difference was preserved as an output. Marginal quantiles plus total-only H1 draws do not determine the missing component covariance. A joint 95% region, paired-difference interval or simultaneous sign probability must not be fabricated from those summaries. A total interval containing zero also does not establish an effect of exactly zero.

The separate conditional plant-share result has a positive saved interval, but it addresses a different response and support: **3,119 cells in four regions**, known-diet coverage at least 80%, at least five known species, and adjustment for richness/coverage and the original covariates. Europe's plant-share response is constant and was excluded. Its saved coefficient is +0.3594524051, interval [+0.0197168020, +0.6299447204]. It is a mean reported plant-diet fraction among classifiable mapped species, not the full six-region log-richness allocation. Its result cannot supply the missing joint uncertainty of the table above. See the [B58E decision](https://github.com/zuizui0223/batter/blob/27b663fd5e778f69f5cac87511215fcebe20dc92/prospective/macro_layered_sdm/STAGE_B58E_RESULT_DECISION.md).

No plant-minus-invertebrate uncertainty, paired-bootstrap joint-sign count or simultaneous interval appears in the executed B58E code or recovered outputs. The corresponding source files were inspected; no claim of exhaustive absence from all possible unregistered analyses is made. EXT14's distinct task is an evidence correction and complete preserved-result readout, while the [original failed primary H1/H2 decision](https://github.com/zuizui0223/batter/blob/27b663fd5e778f69f5cac87511215fcebe20dc92/prospective/macro_layered_sdm/STAGE_B58B_RESULT_DECISION.md) remains unchanged.

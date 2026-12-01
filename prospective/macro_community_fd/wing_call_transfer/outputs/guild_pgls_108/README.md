# Flight filters, sensing partitions — 108-species guild PGLS (exploratory)

Run in a Claude session on 2026-12-01 JST, at the user's request. This is an exploratory
comparative analysis on already-used trait data. It is not a new ecological sample and not
a confirmatory test. It is the "108-species self-classified analysis" that
`../external_guild_validation/DESIGN.md` asked to have archived for exact replay.

## Timeline and freezing
| Time (JST) | Step |
|---|---|
| 16:36:50 | `guild_map.py` written from Denzinger & Schnitzler (2013) guild descriptions, at genus level with species-level Myotis exceptions, **before any trait or outcome values were merged** (only species names were listed). SHA256 `9dc6dc50e487c169f2010076a33903414d8fa60514867bb58cd27b9afa310105`. 25 assignments flagged `uncertain`. |
| 16:37 | `PLAN.md` written with tests T1–T3, predictions and sensitivities (hash in `guild_map.sha256`). |
| 16:38 | `analyse.py` executed once; all results reported below. |
| 18:40 | Re-executed inside this repository (only the input paths changed, see below). `results.json` and `species_guilds.csv` are byte-for-byte identical in content to the first run. |

The Jung & Threlfall (2018) table could not be downloaded from this session (figshare 403), so
the guild labels here are the analyst's own. Agreement with the external labels has **not** been checked.

## Inputs (unchanged repository artifacts)
| File | SHA256 |
|---|---|
| `work/v55b_global/macro_fd_v55b_predictions.csv` | `f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf` |
| `work/v55b_global/macro_fd_v55b_phylo.npz` | `d969cb8a3230db2abe8cf9ba700bbd89f5da3000870c35472e5787848d05be69` |
| `outputs/macro_foraging_wings/species.csv` (stratum count check only) | `3c8168c7dc463aacdf2c5f8112a6e806be5564cb432957e82b7cbdf477e33d8d` |

Rows `design=='primary24' & cohort=='full'`; 122 species with wing, call and mass. Traits are constant
across region rows (asserted). Primary sample: 108 animal-eating species (plant and blood feeders excluded),
47 genera, 13 families; guild counts EA 41, NF 23, NG 22, OA 17, ET 4+1 (ET pooled with EA as "edge").

## Method
PGLS with Pagel's lambda (ML, bounded 0–1) on the mean PHYLACINE correlation matrix; log body mass in all models.
Clutter level: open (OA), edge (EA+ET), narrow (NF+NG). Effects reported as percentage ratios with 95% CIs.
T3 uses genus-held-out BLUP prediction (equal genus weight) and a genus bootstrap (4,999 draws, seed 20261201).

## Results
### T1 — wings track clutter level (prediction met)
| Trait | Open vs narrow | 95% CI | LR p (level vs mass only) |
|---|---:|---|---:|
| AR | +19.6% | +9.6 to +30.4% | 0.00097 |
| Wing loading | +53.1% | +34.1 to +74.7% | 3e-6 |

Certain-only (n = 83): AR +21.5% (+9.6 to +34.7), WL +62.7% (+46.0 to +81.3).

### T2 — narrow space: one wing design, two call designs
| Trait | NF vs NG | 95% CI | split LR p | abs(NF−NG) / abs(open−narrow) |
|---|---:|---|---:|---:|
| AR | −7.3% | −22.7 to +11.1% | 0.40 | 0.43 |
| Wing loading | −5.8% | −23.3 to +15.5% | 0.56 | 0.14 |
| Peak frequency | +89.5% | +21.7 to +195.3% | 0.007 | 2.04 |
| Duration | +342% | +62 to +1107% | 0.006 | 1.89 |
| Bandwidth | −39.1% | −74.4 to +44.8% | 0.28 | 0.61 |

Wing prediction met in the primary sample (ratios < 0.5). In the certain-only sample the AR ratio is 0.57,
so that criterion is **not** met there (WL 0.11). Failure to reject a difference is not equivalence; no
equivalence test was planned. Call contrasts are partly definitional, because the NF guild is defined by
CF-FM flutter detection, and are descriptive only. NF is essentially one lineage (Rhinolophoidea), so this
is about one evolutionary contrast, not repeated convergence.

### T3 — conditional on clutter level, call vs wing for range-wide forest structure (prediction not met)
| Sample | Endpoint | Call vs wing (genus-held-out MSE) | 95% CI | Genera call better |
|---|---|---:|---|---:|
| Primary (108 spp) | canopy height | +0.4% | −28.3 to +21.5% | 21/47 |
| Primary | lower-half PAVD | −9.5% | −48.5 to +19.6% | 19/47 |
| Without Rhinolophidae/Hipposideridae | canopy height | −0.5% | −32.7 to +23.6% | 21/43 |
| Certain only | canopy height | +14.9% | −19.6 to +39.2% | 17/33 |

T3 reuses the V55B response that already failed an unconditional call-vs-wing test; it is exploratory either way.

### Stage-2 vertical label check (support stop, not run)
To test within-vegetation vertical partitioning with an independent label, COMBINE foraging stratum was
cross-tabulated against guild (counts only, no outcomes). Within narrow-space species: A 28 (9 genera,
19 of them NF), S 10 (6 genera), G 2 (2 genera). Ground versus foliage cannot be compared, and A versus S
is confounded with the call-defined NF guild, so no stage-2 test was run.

## Relation to other results on this branch
`../external_guild_validation/DECISION.md` independently reproduced the T1 direction with the published
Jung & Threlfall labels (73 matched species; open 14 vs narrow 28: AR +12.2%, WL +37.7%, Holm p < .05) and
stopped the NF–NG comparison (NF only 2 genera). That run is on a different roster; it is not an exact replay of this one.

## Interpretation offered to the user (not tested here)
Coarse vertical position (above the canopy vs inside vegetation) corresponds to clutter guild, e.g. the
published Erasmy et al. guild-by-height rates; wings track that axis (T1). Inside vegetation wings converge
(T2), and the published Amazon reanalysis (Yoh) shows canopy–understory differences in call traits but not
in wings. This two-stage reading is a hypothesis for the manuscript, not a result of this analysis.
No claim of flight height, within-forest resource partitioning or sensory superiority is made.

## Suggested next step for the repository
Join `species_guilds.csv` (column `guild`) to the verified Jung & Threlfall Table S2 by exact binomial and
report the cross-tabulation and agreement rate for the overlapping species, then rerun T1/T2 on external labels
for this 108-species roster where coverage allows.

## Reproduce
```
python3 -I analyse.py   # writes results.json and species_guilds.csv in this folder
```

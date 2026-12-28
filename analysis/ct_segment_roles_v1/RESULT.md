# Independent public CT segment expansion and exploratory total-digit extension
2026-12-28. #146 stacked follow-up. Frozen plan commit 6e5269a0aa2ac9e3e315aa86cccd18fdcebbcffd; total-digit exploratory extension d423a1c09a0f8be57810fa90ebf0244238c072f6. No canonical DB changes or imputation; no author contact. 335 cells, 93 estimable fits, 482 coefficient rows. Primary CT-only nonfruit within-guild unavailable. All reported significant results below exploratory (nominal CIs, not primary adjusted confirmation).

## New material and comparability
Orkney et al. 2025 (online 2024), DOI 10.1038/s41559-024-02572-9, public CC0 [repository](https://github.com/aorkney/Bats_n_Birds), 111 species received. Exact RDX3 reconstruction directly from files with original blob hashes; author Figure_2_final.R uses cumulative endpoint rows 12 and 18 for III and V. Individual segments recovered by ordered differences of the corresponding end coordinates; no independent specimen remeasurement. 71 adult taxa pass taxonomy and documented injury/major artifact gates; 23 are phyllostomids. Exclusion records preserved. Radius chord is derived, not exact external forearm; possible different sides; source-based CT ossified endpoints need not include unossified tips. Three CT/Rubio overlaps (L. brachyotis, C. perspicillata, G. soricina); segment union 92 spp (24+71-3); raw log lengths averaged equally by source on common species, allometric control via compiled mass, not pooling dissimilar forearm proxies. CT vs earlier complete-triplet total union 186 spp (133+71-18); overlap median absolute percent difference DIII 7.5%, DV 7.3% (max 15.9/19.4%). These differences reflect specimen/species mean, measurement definition and potential cartilage differences; combination is explicitly exploratory, not homogeneous direct measurement. 
All GL(S) trait effects scale is lower-share units per 10% length increase holding other terms fixed. CT-only/Rubio-only relative component models normalize by respective radius chord / forearm length; pooled raw length models adjust body mass. Same forest/panel/family/(guild) FEs as #146; equal forest weights and species/phylo covariance, max model/delete forest/delete species SE; complete deletion fits required for CIs. Capture lower share not true absolute height/process; all structure effects relative repeated species, not individual plasticity.

## Bone components (no D3 terminal reconstruction)
CT-only within-guild 9 forests/5 spp/22 profiles; nonfruit within-guild zero usable matched blocks; broad 14 forests/9 spp fails >=10 spp gate. Therefore **no independent CT-only ecological replication**. Union raw segment model within guild 23 forests/18 spp/127 rows (previous Rubio 22/10/97). Nonfruit within guild 7 forests/4 spp/14 rows, full controls 4/2/8; no direct inference. Broad nonfruit 9/7/24 fails gate. All-family nonfruit within guild exploratory size fit 7 forests/10 spp/21 profiles extremely uncertain. 
| Union model | Forests/spp/rows | D3partial | M5 | P5sum |
|---|---:|---:|---:|---:|
| within-guild mass | 23/18/127 | -.256 [-.635,.123] | +.157 [-.121,.435] | +.044 [-.132,.220] |
| broad mass | 23/21/140 | -.196 [-.495,.104] | +.124 [-.052,.301] | +.060 [-.172,.292] |
| broad full (mass+peak/band+AR/WL) | 23/13/114 | -.297 [-.601,.006] | +.095 [-.199,.389] | +.186 [.069,.304] |
| broad mass, identical full rows | 23/13/114 | -.221 [-.627,.185] | +.140 [-.161,.441] | +.086 [-.209,.382] |

Broad full P5 nominal p=.005, conditional partial R²=.237; M5=.022, D3partial=.178. P5 effect not supported by size-only same rows or within-guild; covariate adjustment changes apparent association. Source indicator sensitivity broad mass P5=.064 [-.207,.334], D3partial=-.205 [-.527,.116]. Thus #146 component pattern has limited corroboration in enlarged combined dataset, not a robust effect of a particular bone or independent validation. Native known-effort ordinal endpoints have at most 3 forests; no center/width/spread fit. Lower/upper30 environment interactions all include zero in available component models.

## Exploratory measured total-digit lengths (CT endpoints and #146 full triplets)
| Union model | Forests/spp/rows | DIII | DV |
|---|---:|---:|---:|
| broad family mass | 24/38/183 | -.190 [-.366,-.014] | +.271 [.107,.434] |
| broad family full | 24/25/156 | -.291 [-.530,-.052] | +.315 [.063,.566] |
| broad mass, same full rows | 24/25/156 | -.260 [-.478,-.043] | +.278 [.077,.479] |
| within-guild mass | 24/35/167 | -.238 [-.575,.099] | +.268 [-.047,.584] |
| within-guild full | 24/22/140 | -.472 [-1.154,.211] | +.366 [-.250,.983] |
| fruit full | 24/14/113 | -.698 [-1.326,-.070] | +.512 [-.105,1.130] |
| nonfruit broad mass | 9/11/37 | -.048 [-.279,.183] | +.305 [.072,.537] |
| nonfruit broad full | 9/11/37 | +.065 [-.436,.566] | +.242 [-.092,.576] |

Total-length union family-wide opposite effects persist with size and all controls; signs retained on exact full rows. Like #146, DIII candidate upper-layer association in fruit, DV lower-layer association in nonfruit. Nonfruit full loses nominal support after adding controls, despite earlier-source-only D5 +.240 [.026,.453]; the extra species/sources do not strengthen this particular result. Nonfruit fine guild only 6 forests/8 spp/27 profiles, below gate. All-family nonfruit within-guild 6 forests/17 spp/39 rows mass model DIII -.255 [-1.735,1.224], DV +.264 [-.920,1.447]. Full model lacks complete uncertainty (11 spp). Direct exploratory interaction (nonfruit minus fruit slope, mass x nonfruit; full within-guild 24 forests/22 spp): DIII +.435 [-.937,1.807], DV -.082 [-1.148,.985]. Broad full corresponding +.535 [-.137,1.207], -.115 [-.667,.438]. **No defensible guild-specific division based on interaction**, despite subgroup directions. Same-source CT-only total fits unavailable with coverage; this remains overlapping evidence rather than independent external ecological replication.
Total length lower/upper30 PAVD context full within-guild: 13 forests/15 repeated spp, lower DIII -.448 [-1.620,.724], DV +.233 [-.235,.701]; upper30 DIII -.060 [-.647,.527], DV +.090 [-.523,.704]. No environment response established. Native width still up to 3 forests.

## Reproduction
Run extract.py (raw audit), OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python run.py, total_extension.py, guild_interaction.py, then validate.py. Archived raw inputs, source hashes, matched profiles, support table, coefficients, diagnostics. Guild interaction is after total-digit result, explicitly exploratory. No validated A. fimbriatus acoustic pair or A. obscurus full digit from these CT samples. Next coverage bottleneck is shared multi-species same-guild forest profiles (rather than simply number of trait-only species) and effort-corrected multilayer observations. 

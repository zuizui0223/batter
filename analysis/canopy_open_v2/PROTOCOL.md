# canopy_open_v2: voice, bone and measured canopy openness, public data only

Written 2026-12-25 before relating any trait to openness in Apennines or Kilimanjaro. Follows `canopy_gap_v1`, whose result rests mostly on Aargau.

## Sources that could be read (all public; no author contact)
| Source | Canopy measure | Bats |
|---|---|---|
| Apennines, Cistrone et al. (10.1016/j.foreco.2026.124382), database tables `exp_cistrone_*` | percent open sky, 20 beech plots, measured at insect traps in both layers | passes by species, ground and canopy |
| Kilimanjaro, Byamungu et al. 2021 (10.1111/ddi.13403; figshare 14958312), archived in `v16/` | canopy closure per plot, 64 plots | activity of 20 sonotypes; third and fifth digit lengths |
| Belarus, 8 plots, from `canopy_gap_v1` | gap / closed canopy | two heights |

Not reachable from this environment, so not used at plot level: Borneo (Zenodo 7740421, airborne lidar at 100 m) and the Swiss roost forests (EnviDat 306, lidar). Borneo's published totals by forest class are kept as a description only.

## Measures
- Openness response of a species, O: Spearman correlation across plots between its records and openness. Apennines: passes in both layers together against mean open sky of the two layers. Kilimanjaro: activity against 100 - closure, partial for elevation, in the 34 plots of the seven habitats below about 2,100 m (mai, sav, sun, cof, hom, gra, flm).
- At least 5 records. High-duty-cycle bats excluded, as in `voice_bone_v1`. Sonotypes known only to family excluded (their digit lengths are family means).
- Voice: -log bandwidth in Apennines. In Kilimanjaro bandwidth exists for six types only, so voice is -log peak frequency (nine types); bandwidth is a sensitivity check.
- Bone: log(third/fifth digit) from the Kilimanjaro source itself. Apennine species have no digit data except one.
- Apennine label mapping: crypticus -> nattereri, myotis/blythii -> myotis, kuhlii/nathusii -> mean of the two. *M.* cf *mystacinus* has no bandwidth.

## Three tests, Holm across them
- **H1 voice.** Narrower/lower calls go with a more positive O. Statistic: mean of the two within-region Spearman correlations.
- **H2 bone.** Longer third relative to fifth digit goes with a more positive O (Kilimanjaro).
- **H3 height.** Sorting by voice between the lower and upper detector is weaker where the canopy is open. Binomial model, upper out of upper+lower, plot and species effects (ridge 0.1), effort offset, voice x openness. Apennines: openness shuffled among plots. Belarus: gap/closed swapped within plots, all 256 cases. One-sided P values combined by Stouffer.

H1 and H2 need three nulls: trait shuffled over species, Brownian trait on the tree, openness shuffled over plots. All three below .05: supported. Shuffle and plots below .05 but not the tree: a pattern across species that cannot be told from ancestry. H1 also needs a positive sign in both regions.

Sensitivity: 1 and 10 records; peak frequency in Apennines; bandwidth in Kilimanjaro; all 64 plots; forest plots only; canopy height; without molossids; one species or one plot left out.

## Known beforehand
- Apennines: earlier models in this repository found that openness did not improve prediction of the two-layer split (V2_LOCAL_STRUCTURE_DECISION, five taxa) and mention earlier frequency/openness nulls. Openness and record totals per species were seen.
- Kilimanjaro: its record totals and the plot values of one sonotype (Sono1) were seen while checking the file. The authors report that vegetation affects bat functional composition; which traits is not stated in the abstract.
- Belarus: layer differences for three plots were seen in `canopy_gap_v1` (weaker in the gap in two of three).
- Borneo: totals by forest class were seen; long-range types fall in heavily logged forest, against H1. This is reported whatever happens here.

## Limits
Two mountains, few species. Apennine openness spans only about 9-30 percent. Kilimanjaro openness includes farmland and savanna, so it tests open against closed habitat more than gaps within forest. Recorded activity is not density. Nothing here uses a point cloud.

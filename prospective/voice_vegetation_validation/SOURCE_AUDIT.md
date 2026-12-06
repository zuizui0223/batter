# Height-resolved acoustic source audit

Date: 2026-12-06 JST. This audit inventories saved observations and their spatial and sampling support. It performs no ecological model fitting and does not rerun a completed test.

## Source snapshot and scope

The observation snapshot is `d2c5cd72950225e32e5fd27b936d37399b3d9524`, branch `analysis/joint-digit-frequency-layer-20261205`. The input is `prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv`, restricted to `method == acoustic`. It contains **108 species-by-forest rows from nine landscapes**, including recorded zero-total rows; only 99 rows have a positive endpoint total. These counts do not impose a trait-completeness or minimum-activity filter. Species are shared across landscapes.

The accompanying [acoustic_site_metadata.csv](acoustic_site_metadata.csv) retains all nine landscapes. Its seven nonmissing coordinates comprise six values already archived in `resource_climate_layers/field.csv` and one explicitly reported research-station coordinate recovered from the original Nouragues paper. Coordinates for Apennines and Greensboro remain missing. No city centre, geocoded attraction, midpoint, or nearby study was substituted.

## Spatial support for a coarse GEDI join

| Landscape | Coordinate basis | Consequence for the vegetation join |
|---|---|---|
| Amana | Archived study reference | A coarse landscape descriptor; not a recorder-level vegetation measurement. |
| BDFFP | Archived study reference | A coarse landscape descriptor; capture and acoustic data share this landscape. |
| Bavarian | Archived study reference | Ten stands are pooled; a single coordinate cannot restore their individual vegetation gradients. |
| Thayatal | Archived park reference | Sixteen acoustic sites are pooled; preserve park-level location precision. |
| Aargau | Archived `regional_proxy` | A derived regional location, not verified recorder coordinates; flag this explicitly in all joins and analyses. |
| Belarus_E1 | Archived park reference, 52.6758 degrees N | Outside the nominal 51.6 degrees N GEDI latitude limit. Do not borrow the nearest supported cell. |
| Nouragues | Saut Parare research-station reference in original Methods | Two towers are 180 m apart; station coordinate can support a coarse descriptive join, not exact tower-footprint matching. |
| Greensboro | Unresolved for GSC in checked inputs | Leave unjoined until the actual GSC recorder locations or a documented study reference are recovered. |
| Apennines | Unresolved in checked saved input tables | Leave unjoined; the available stand variables are not latitude/longitude. |

Nouragues coordinate provenance is [Gomes, Appel & Barber 2020, Methods p3](https://ppbio.inpa.gov.br/sites/default/files/Gomes_D_G_E_et_al_2020_PeerJ.pdf), DOI [10.7717/peerj.10591](https://doi.org/10.7717/peerj.10591). Its printed coordinate is 4 degrees 2 minutes 30 seconds N, 52 degrees 40 minutes 30 seconds W. Conversion is `4 + 2/60 + 30/3600 = 4.041666666666667`; `-(52 + 40/60 + 30/3600) = -52.675`. The spatial object remains the station, not either of the two microphones.

The [Greensboro source study](https://www.mdpi.com/2073-445X/10/10/1087), DOI [10.3390/land10101087](https://doi.org/10.3390/land10101087), reports 36 degrees 4 minutes 48 seconds N, 79 degrees 49 minutes 10 seconds W for the **UNCG Peabody Park wetland study area**. The height-resolved inventory instead uses the **Greensboro Science Center (GSC)**, approximately 7.5 km away. The printed UNCG coordinate is therefore not a valid substitute for GSC.

## The endpoint definitions are heterogeneous

The nine rows are not nine equivalent measurements of the same pair of heights. Preserve these differences before deciding on an analysis roster:

| Landscape | Lower / upper recorder placement | Essential observation limitation |
|---|---|---|
| Aargau | 1.35 m / canopy 13.5–30 m, reported mean 18.9 m | Regional counts pool 32 plots; per-device uptime is unavailable in the checked inputs. |
| Amana | 2 m / 24 m | Reported recorded effort is 4,175 / 4,649 minutes. The 17 m middle level is excluded from the endpoint inventory. |
| Apennines | 1.3 m / canopy 6.3–15.8 m | Exact per-plot recorder heights are absent from the source S2 Data sheet, despite the legend. Trap heights in S1 cannot replace them. |
| BDFFP | Lower reported interval 0–10 m / upper approximately 30 m | Earlier quadrature of the lower interval is a model approximation, not extra measured strata. |
| Bavarian | 1 m / ten measured canopy placements, mean 24.31 m | Current endpoints use ground and the archived canopy level; do not replace this with the original study's separate above-canopy position. |
| Belarus_E1 | Representative 3 m / 19 m in closed canopy | Seven matched nights; only one of the original study's plots. |
| Greensboro | Approximately 8 m `woods` / 11 m `wild` | **Different horizontal sites**. The roof station is excluded, but horizontal context remains confounded with height. |
| Nouragues | 1.5 m / 45 m | Upper recorder is **above canopy**; local canopy is approximately 40 m or lower. Keep this separate from a strict within-canopy comparison. |
| Thayatal | Representative 2.3 m / 13.9 m | Species counts pool 16 sites sampled three times. |

In the source archive, each forest has one upper/lower effort ratio. All are nominally 1 except Amana (4,649/4,175). Equality of nominal effort, scheduled recording windows, or files with recorded calls does not establish equal operational uptime or equal species-specific detection. Counts also use different units across studies: passes, sequences or detected minutes. The present source inventory preserves the original counts and does not pool them as interchangeable absolute abundance.

Nouragues sampling was 10–19 April 2018, whereas the recovered GEDI product summarizes 2019–2023. Other surveys also predate this vegetation product. A containing-cell join is a historical landscape proxy, not synchronized vegetation at the observation time. The final join must retain this temporal limitation and distinguish a successful spatial match from ecological admissibility.

## What the saved files already permit

1. Join the six in-range, documented reference coordinates to the recovered global 12 km vegetation grid while retaining the coordinate type and original 16 height bins. The actual number of matches depends on valid containing-cell support; six candidate coordinates do not guarantee six valid profiles.
2. Produce a complete joined/unjoined source ledger, retaining Belarus, Greensboro and Apennines with explicit failure reasons. No nearest-cell substitution or imputed profile is justified by this inventory.
3. Compare the original capture predictor definition with the available vegetation bins before constructing an acoustic interaction. Do not equate a canopy-height proxy or open/closed category with measured upper foliage density.
4. Keep the result, if later fitted, at the level of recorded acoustic layer allocation unless detection is separately calibrated. None of the checked input tables provides a species-by-layer-by-vegetation detection calibration.

The more spatially extensive Polesia and BatAMP archives were also located, but they are different endpoints and are not included in this height-resolved ledger. Their previously saved source and model decisions are left intact.

## Pinned repository evidence

All paths below are relative to `prospective/macro_community_fd/wing_call_transfer/` at the snapshot above:

- `resource_climate_layers/field.csv` and `prepare.py`: six archived acoustic reference coordinates and their grains.
- `functional_layer_manuscript/height_sdm/RESULTS_JA.md` and `prepare.py`: six-landscape layer definitions, nominal effort and original study references.
- `multicontinent_observed_strata/SOURCES_JA.md`: original table and effort provenance, including Thayatal and Bavarian surveys.
- `multicontinent_strata_profiles/germany_instrument_heights_m.csv`: all ten German placement heights by archived layer.
- `multicontinent_strata_profiles/belarus_matched_nights.csv`: matched E1 dates and closed-canopy counts.
- `functional_layer_manuscript/acoustic_resource_validation/README.md` and `prepare_italy.py`: Italian S1/S2 schemas and recorder-height limitations.
- `foraging_transfer/greensboro.py`, `greensboro_seasons.csv`, and `RESULTS_JA.md`: simultaneous-date restriction, scheduled effort and the two horizontally separated GSC stations.
- `foraging_transfer/lagged_activity/RESULTS_JA.md`: recording-position/time audit for Nouragues and other acoustic panels.

The later `JDF29_PRIORITY_ACOUSTIC_RECOVERY_DECISION_20261205.md` documents an additional Nouragues species from the same campaign. That does not add another forest, and this source audit does not silently modify the pinned six-species `field_inventory.csv` endpoint.

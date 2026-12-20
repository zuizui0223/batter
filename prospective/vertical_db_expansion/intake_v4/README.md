# Original-source intake v4 (2026-12-21 JST)

Source-census extension only; not a new independent validation result. Replay:
`python build_v4.py BASE_V3.sqlite OUTPUT_V4.sqlite`.

## Admission
Henry et al. 2004, Taï National Park, Côte d'Ivoire (DOI 10.1017/S0266467404006145).
Full original article text recovered at https://www.academia.edu/112314707/Species_composition_abundance_and_vertical_stratification_of_a_bat_community_Megachiroptera_Pteropodidae_in_a_West_African_rain_forest . Table 1, p.24; methods pp.22–23; results prose pp.24–25. Exact 8-species analytic table (532 capture events); prose adds two canopy captures of the savanna visitor excluded by the original authors, retained separately (534 total). Nets 2.5 x 10 m, actual elapsed net-hours 972/1080 and 1201.25/1800.75. Four lower stations and one upper station within same approximately 25 km² forest; same years/seasons, not matched stations; original authors compare within-lower and between-stratum spatial similarities, insufficient to eliminate spatial confounding. Two recaptures reported in total but not allocated to taxa/strata. Original labels retained pending synonym/species-concept review. Counts are not abundance estimates.

The original six-taxon subset (499 captures) was historically exposed. Admit one forest in a separate retrospective landscape-level evaluation inventory (8 source analytic taxa, pooled across years); do not use as pristine holdout or as a matched-plot estimate. Annual native table retained for temporal sensitivity. No change to frozen binary rows or pre-existing eligibility/designs. `v4_retrospective_binary` is an explicit union view of original working inventory and new Tai pooled observations; this is NOT a new primary/model-ready cohort. GEDI, horizontal SDM, wing and guild coverage must be joined and audited before a model can be claimed to run.

## Other retrievals
Duco et al. 2023, AJCB 12:304–313: methods plus Tables 2–4, Fig 8, 15,332 captures. Ground 0–3 m; subcanopy 10–15 m; exact species-by-subregion/habitat totals and habitat-by-layer totals reconcile, but no joint forest-by-species-by-layer table. Do not assign captures from margins or treat pooled habitat categories as individual forests. Source: https://ajcb.in/journals/full_papers_dec_2023/AJCB-Vol12-No2-75868_Duco%20et%20al.pdf .
Clarke et al. 2005 Trinidad: original Tables 2–3; exact method and effort by site, species by site only. Repository historical EXT2 branch confirmed same absence of joint counts, contrary to attachment wording. Ground 6 x 2.6 m, upper 12 x 3 m. Harp captures separate. Seven sites one landscape, not independent seven forests.
Simandou (Guinea) original survey, chapter 6: new regional lead, 63 ground,73 canopy,140 harp; highland canopy not sampled. No new count-level forest accepted.
Audit maps all 31 attachment rows (34–64 zero-based physical CSV record indices) plus 4 new leads; review depths make pending and prior-only rows explicit. 510 is a bulk row, not 510 full text reviews. Model-ready independent holdout count unchanged. No original-source PDFs redistributed.

## Taï readiness
Original Table 1 forearm means and SD/n, broad diet from Results, and station coordinate/canopy height from Methods are separately transcribed. Diet is not a complete foraging-mode guild classification; historical taxonomy remains unresolved. All 24 previously retained year/layer/taxon cells match the original full table. Source forearm means allow an observed capture-rate-weighted CWM diagnostic; no GEDI, full wing-digit coverage, or horizontal SDM model result is implied. Current frozen species coverage table has zero exact original-label rows for the new Tai species; source labels must be linked with explicit review rather than substituted silently.

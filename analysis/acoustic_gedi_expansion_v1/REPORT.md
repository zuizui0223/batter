# Acoustic GEDI expansion: landscape-level foraging ecology
2026-12-28; extension of PR131, not a new canonical DB release.

## Acquisition
Four previously unmatched acoustic landscapes were queried from public GFZ GEDIDB L2/L4 V003 TileDB, without credentials. Raw unique shots: 53,306; primary quality/radius eligible shots: 24,410 (Aargau 6,830; Thayatal 5,651; Nouragues 1,109; Redwood_CA 10,820). All four pass >=30 shots and >=2 dates; 14 -> 18 matched landscapes overall, 3 -> 7 acoustic landscapes. No new bat detections or survey forests. Nouragues/Redwood_CA coordinates are approximate; all are landscape reference coordinates, not recorder-level matches. Belarus is outside nominal GEDI latitude; Apennines exact corresponding location unverified; Greensboro remains excluded. Keep original seven-bin upper30 metric and frozen scales; new six-bin summaries use the seven-bin finite-shot gate, unlike the original six-bin summaries. Near and 20–30 m comparisons are sensitivity checks, not replacement primary tests.

## Primary ecological results
Within survey panels, aerial minus animal-gleaning mean upper-share, equal species and forest weighting:
- Aargau +0.223; Bavarian -0.021; Redwood_CA +0.288; Thayatal -0.089.
- Four forests with at least one species per guild: average +0.100, positive 2/4. Excluding approximate coordinates: +0.038, positive 1/3.
- At least two species per guild: only Aargau and Thayatal, mean +0.067, positive 1/2. Thus no generalizable guild contrast (and no inferred guild difference in trait-by-environment effects).

Complete-case aerial joint model (wing digit ratio, peak frequency, search bandwidth and mass, all log-standardized using frozen scale, with block-centered contrasts and forest-balanced weights) has 36 rows / 16 species / 7 forests, up from 14 / 9 / 3 (previous fit gate failed).
Upper30 interactions, beta [approximate delete-forest/species jackknife 95% interval]:
- wing digit ratio -0.252 [-2.127, 1.622]
- peak frequency -0.117 [-1.544, 1.309]
- search bandwidth -0.067 [-0.701, 0.567]
Separate trait-plus-mass models likewise do not provide robust evidence (approximate p=0.423, 0.957, 0.876 respectively); all are exploratory, not independent confirmatory tests.
Repeated-species complete-case analysis: 5 forests, 7 species; fails gate. Animal-gleaning joint model: 2 forests, 6 species; fails gate. Direct shared-panel joint model: 2 forests, 12 total species; fails gate. No ecological effect inferred from unavailable estimates.
The outcome is reported upper-layer share, not precise flight height, abundance, foraging observation, or detection-corrected occupancy. Neither acoustic detectability nor phylogenetic covariance is explicitly corrected in this restricted exploratory expansion. No new claim about physiological mechanisms, competitive displacement or plasticity.

## Conclusion
Added GEDI support improves ecological coverage but does not establish that canopy density changes the relative functional roles of wing morphology and acoustic traits between aerial and gleaning insectivores. A positive overall mean is not a consistent difference among forests. More matched, multi-species gleaning panels and repeated species are needed; adding GEDI alone cannot resolve the biological support gap. Do not replace PR131's established evidence with this exploratory subset or treat failed gates as null effects.

## Reproduce
From this directory, Python with numpy/pandas/scipy/tiledb: run fetch.py (public unsigned S3, or restore the raw checkpoint), environment.py, run.py. Raw checksums in raw_receipts.csv; environment_new.csv is the derived sidecar. No modifications to canonical database. All analysis tables retain failed gates. PLAN.md and candidates.csv frozen on the branch before fitting.

Frozen raw checkpoint: Library file BatVertical_GEDI_acoustic_raw_20261228.tar.gz (library ID libfile_fde3_f-bd72c9d709908191a6ca79b6708cc2da_1e1da98b40588191839bd5ad8bf70213); SHA256 5f7ae8b0abc2965bee913e2ade968cebeeb78ba3d7414a973ca5278e571e86cb. Extract in this directory before environment.py. Raw per-shot observations are stored separately from the git sidecar.

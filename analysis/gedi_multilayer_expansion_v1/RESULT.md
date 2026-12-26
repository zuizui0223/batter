# Expansion of GEDI × functional vertical niche, 2026-12-26

Base main ab44e3d5324d627ad40f317116595ae29e21d6e2; DB v1.2. Follow-up to gedi_niche_response_v1. Public GFZ gediDB V003 L2B footprints (https://gedidb.readthedocs.io/en/latest/user/tiledb_database.html). Actual raw snapshots, query coordinates and code frozen here; DB canonical tables left unchanged to preserve v1.2 reproducibility. This is an analysis-side extension, not a newly versioned DB release.

## Coverage and provenance
Four new sites relative to the existing ten footprint forests. 5-km radius around documented landscape/plot centroid; not necessarily forest-only nor net location. Native PAVD bins 0–35 m. 30–35 m PAVD is the seventh raw layer mean; 25–30 m the sixth. The quality procedure is L2B rel3 flag=1, sensitivity .9–1, RH99 5–90 m, valid pgap and seven nonnegative finite PAVDs with positive sum, deduplication of shot IDs. >=30 shots and >=2 days. 2019 onward; landscape summaries not historical contemporaneous measurements. Sensitivities near (2 km), early (through 2023), highQ, tall retained.

| Forest | Raw unique shots | 5-km quality shots | Dates | PAVD 30–35 m |
|---|---:|---:|---:|---:|
| Bavarian | 22565 | 12508 | 27 | .027387 |
| Pakitza | 4190 | 2568 | 10 | .065872 |
| PedrasGrandes | 6754 | 3864 | 13 | .015591 |
| San_Rafael | 2233 | 1201 | 7 | .030949 |

- Bavarian: DB reference point only, not survey plot; 3 strata detection profiles, four complete trait species.
- Pakitza: original station point 11°56′47″ S, 71°17′00″ W (Ascorra, Solari & Wilson, Smithsonian chapter https://repository.si.edu/server/api/core/bitstreams/e9a7c128-b81a-4f2d-9fde-1482711c6080/content); captures 1987–1992 in different habitat types, unequal stratum effort not recovered. Five native strata. Not an effort-adjusted sample.
- PedrasGrandes: Carvalho, Fabián & Menegheti 2013 https://doi.org/10.1590/S1984-46702013000500004, primary study site 28°29′01″ S, 49°15′19″ W (old approximate DB coordinate displaced ~9 km). Mist-net area × hours by stratum 26910, 26460, 26460. Lower stratum sampled July 2005–July 2007; middle and upper October 2009–September 2010. Correct profiles by published efforts but never classify as concurrent, because time and height are confounded.
- San_Rafael: Celis Reátegui & Hidalgo Vílchez 2019 https://hdl.handle.net/20.500.12737/7998, methods pp.19–23 and Table 1. All four 12 × 2.5 m nets vertically contiguous, simultaneously deployed over .5–10.5 m April 2017–February 2018. Equal exposure inferred from design, not audited per-net logs. Six UTM points easting/northing (708900,9606000), (709009,9606017), (709152,9606174), (709192,9606174), (709035,9606126), (708964,9606151). Centroid (709042,9606107), transformed as UTM 18S WGS84 (zone/datum assumed from Iquitos location, not specified in the text). DB's 448 counts equal original total; only understory covered so not whole-canopy vertical niche.
- Belarus_E1 52.6758°N outside GEDI nominal coverage; not treated as no canopy. BDFFP excluded from multilayer model because ambiguous middle layer order (as previous). Paranapiacaba had three matched species, below minimum four. No imputation or reconstructed height.

## Native multilayer outcomes
Min 10 counts, 4 species/panel, complete finger/peak/band/mass. 3 forests and 17 profiles with original DB effort; adding San Rafael simultaneous equal design gives 4 forests/24 profiles/21 species. All six exploratory forests yield 40 profiles/25 species, 120 same-panel species pairs; capture-only four forests/29 profiles. Methods and sampled vertical ranges differ profoundly: these are not absolute-height or actual seven-layer predictions. Within-panel relative center, SD-width, pair overlap (sum of min proportions, same native layers), and center spacing modeled separately. Equal forest weights; pair trait distances absolute; no causal or phylogenetic inference; linear models are diagnostic and poorly conditioned in small samples. CV leaves forest out; evaluates within-panel centered outcomes, not absolute abundance. No p-values because small independent forest count, not species-pair count.

| Sample | Outcome | No traits | Traits | Add peak×upper30 | Add both acoustic interactions |
|---|---|---:|---:|---:|---:|
| Effort+design (4) | center | .03882 | .03800 | .06242 | .06742 |
| | width | .00403 | .00331 | .00447 | .00819 |
| | overlap | .03594 | .03862 | .05754 | .06623 |
| | spacing | .03275 | .03149 | .05077 | .05069 |
| Exploratory (6) | center | .03269 | .02497 | .02605 | .08027 |
| | width | .00479 | .00556 | .00392 | .00940 |
| | overlap | .03378 | .03551 | .04346 | .05677 |
| | spacing | .02677 | .02698 | .03902 | .04306 |

Width has an exploratory peak-interaction gain only in heterogeneous six-forest sample, not effort/design sample or capture-only vs null. No robust multi-layer width, overlap or spacing modulation. Effort/design four-forest joint center coefficient exceeds unit scale (unstable extrapolation), further warning against interpreting.

## Capture upper-share extension (complementary binary center)
95 species-forest records, 33 species, ten forests, up from 76/32/seven. Same prior complete-case trait/size inclusion and four species per panel, equal forest and panel weights. Two-bin upper share is not 3D niche breadth. The upper30 environment scale fixed across 14 measured landscapes; affine scaling does not use outcomes. Baseline finger, peak, band, mass with/without acoustic×upper30. Evaluation is centered within forest (no absolute height prediction). Unlike multilayer Pedras effort adjustment, binary data inherit prior DB upper_share pipeline; no blanket effort certification.

| Sample and holdout | Folds | No traits | Four traits | Peak×upper30 | Band×upper30 | Peak+band×upper30 |
|---|---:|---:|---:|---:|---:|---:|
| All, forest |10| .07530 | .05512 | .04799 | .05537 | .05027 |
| All, forest + genus |9| .06965 | .07239 | .06153 | .07262 | .05922 |
| Exclude Pedras, forest |9| .07564 | .05660 | .05040 | .05792 | .05297 |
| Exclude Pedras, forest+genus |8| .06932 | .07882 | .06693 | .07941 | .06456 |
| Exclude Pedras and Pakitza, forest |8| .08135 | .06148 | .05491 | .06478 | .05821 |
| Exclude Pedras and Pakitza, forest+genus |7| .07495 | .09020 | .07833 | .09198 | .07526 |

Peak interaction reduces forest-held-out MSE 12.9% vs four-trait baseline in 10 forests, improves 7/10 (Salto essentially flat); joint model reduces forest+genus MSE 18.2% vs baseline and 15.0% vs no traits. Strict removal of two new imperfect forests retains LOFO gain but genus-purged joint narrowly fails null baseline. Complete sample joint coefficients finger +.278, peak×upper30 -.172, band×upper30 +.023. Repeated-species/forest FE with wing, peak and band interactions: 86 rows, 24 species, 10 forests, peak -.145; leave-one-forest estimates all negative (-.180 to -.100). This is a direction robustness check, not statistical significance. Not independent prospective confirmation, prior exploratory selection; no causal or atmospheric detection correction and no direct phylogenetic covariance. Candidate interpretation: denser upper structure steepens negative peak-frequency gradient of capture upper share; bandwidth less consistent, not equivalent to width. No claim of density versus gap separation; no new gap metrics combined across different sources.

## Reproduction
Python with numpy, pandas; run python analysis/gedi_multilayer_expansion_v1/run.py from repo root. Frozen four compressed raw inputs are sufficient; public fetch.py is optional, requires tiledb 0.36.1 and network, current database updates may change bytes. All outputs and source coordinate/effort records here. 

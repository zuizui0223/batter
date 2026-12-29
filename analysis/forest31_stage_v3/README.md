# Forest31: sensory localization and mechanical access as distinct axes of a resource-conditioned 3D SDM

**2026-12-29. Parent PR #192, c1ac7735a7164d7262b5d30a0e393729933a89d3.** Post-review scenario extension, not independent validation of #192. Preserve the 31-forest comparison frame and all 19 documented external fruit diets; do not select species by response sign. Source-level acquisition and matching are documented in SOURCES.md.

## Ecological decomposition

`H(s,f) * A(s,f,z) * D(s,f,z) * C(s,f,z)`

- H: parent climate-range suitability score (not an occupancy probability).
- A: external observed diet stature affinity × independent local plant height/occurrence/count proxy. Not ripe fruit abundance or trait-predicted diet.
- D: relative acoustic localization opportunity, exclusively call peak, target diameter scenario, two-way transmission/attenuation, threshold and local PAVD scenario. The fruit model explicitly mixes an unconstrained nonacoustic channel and this scenario (0.5/0.5 central; 0 and 1 alternatives). This is not an estimated proportion using smell.
- C: relative post-detection approach accessibility, exclusively mass, aspect ratio, wing loading and PAVD. Span inferred from weight, AR and WL; bank 45 degrees, fixed air density 1.2 kg/m3, CLmax 1.5; clearance = span+2*turning radius. C=exp(-k*clearance*PAVD), k=0.5,1,2. Neither actual prey captures nor measured inter-tree gaps.

Sonar uses source SPL at 0.1 m and target strength referenced to 1 m: received SPL = SL+TS-20-40log10(r)-2alpha*r. Fruit TS scenario -20+40log10(width/20mm), clipped [-50,5] dB; missing diameter 20 mm tagged with weighted coverage. Nominal temperature 25 C, RH70%; source level 95 dB, threshold 20 dB central; alternatives 90/40,105/10,95/70 dB. A measured exact-species ABR interpolation is used only within observed frequency support, none among the fruit19. ABR is not behavioral detection threshold. Clutter proxy r_eff=r/(1+PAVD*r); D acoustic component r_eff²/(1+r_eff²). No fit to capture labels. C and D are indices, not estimated conditional probabilities. Frequency is not a complete description of acoustic detection: SL, duration, beam direction, passive cues, target strength, masking and behavioral sensitivity remain unresolved. Mechanical access is not synonymous with actual capture.

Primary columns: 0–30 m, the six original GEDI PAVD bands, split at local RH99/2 for comparison. No extrapolated structural information above 30 m. Resource mass outside 0–30 m is not treated as absence; support_mass retains amount retained (median 0.977). Four matched arms use exactly same plant and forest/species support, and conditional masses normalized within 0–30m. Distinguish climate-layer score (sum=H) and unnormalized climate×food×stage index (sum changes with resource/stage constraints). This is an ensemble of forest columns, not a global contiguous voxel raster. The comparison to upper/lower observed capture is a proxy (sampling strata may not equal RH99/2). The parent 19-species full-height result remains intact.

## Acquired evidence

- Geipel et al. source: 638 measured ABR frequency×individual rows, 22 individuals/9 species; 34 individuals/12 species/1,700 calls. Canonical call frequencies already populated those matching species, no claim of 12 new gap fills. Nine exact ABR matches globally; four in frame; zero in fruit19. Own-measured acoustic peaks show reported interpolated ABR thresholds 46–91.2 dB. ABR and behavioral thresholds are distinct.
- Miranda et al.: 15 species, 59 flight individuals and 74 morphometric individuals. Species-level summaries (not 59 independent species). Derived wing loading from means of mass, span and AR only for gaps, five globally, two forest31 taxa, one fruit19 species. Independent genus-held ridge (fixed penalty 1; log traits and log acceleration): mass MAE 0.432 m/s², mass+AR 0.255, plus derived WL 0.277. This supports an association between wing shape and take-off performance, NOT capture probability. No model fitted on observed vertical use.
- Barber et al. moth-tail attack experiment: raw file 348 rows, one predator species, Eptesicus fuscus. Intact A. luna body captures 30/87 (34.5%), ablated 61/75 (81.3%); paired across 8 bats mean difference 41.6 pp, Wilcoxon p=.015625. Prey acoustic deflection can affect actual capture after an attack. This explicitly prevents attributing all capture success to wings. Not a cross-species wing experiment. No unpaired latency rows joined to trial order.
- Global compiled matrix: 1,476 species; 520 acoustic, 477 wing, 352 both. Among 141 forest31 taxa: 103 acoustic, 108 wing, 87 both. Among fruit19: 13 acoustic, 18 wing, 12 both. Missing combinations never imputed as zero. Canonical taxonomy aliases of exact congeners only; Tonatia saurophila unresolved split not assigned. Existing base is reused, not 1,476 newly acquired species.

## Results on matched support

228 projected columns (12 species ×19 forests), of the 589 registered targets; 78 observed rows from 18 forests, with 77 rows/17 forests in within-forest comparisons. No change to the original 19-taxon primary analysis. Equal-forest centered MSE and slope of observed upper share on modeled upper share (positive slope = same direction, not calibrated slope):

| arm | centered MSE | forest centered slope | same-species centered MSE |
|---|---:|---:|---:|
| food only | .041606 | 1.809 | .045605 |
| food + D | .041475 | 1.795 | .045831 |
| food + C | .040468 | 1.679 | .046397 |
| food + D×C | .040309 | 1.665 | .046600 |

Paired equal-forest joint centered MSE gain 0.001296 (bootstrap across 17 forests 95% interval [0.000449,0.002232], 14/17 positive). Descriptive post-hoc comparison with scenario choices, NOT independent test of capture stages or a calibrated prediction score. Smaller centered error is not a causal test; slope remains positively associated with resource ordering. Within-species among-forest error slightly worsens; no support for resource-stage-driven plasticity from this result. Higher support filter (≥50% weighted measured diameter, ≥90% retained height resource) retains 70 rows with similar direction for forest contrasts. Median absolute shift in predicted upper share across all 228: D 0.41 pp, C 1.18 pp, joint 1.47 pp. Across 1,254 non-tied modeled within-forest species pairs, 40 reverse (3.19%); 96.81% preserve the food-derived ordering. Non-independent model outputs; this is not observed rank conservation. The central parameterization suggests wings modulate resource-based separation more than acoustic localization for fruit bats, but this is model-conditional; no relative causal effect of sensory and wing traits can be inferred. Across tested scenarios the within-forest resource relationship persists. See scenario_column_summary and ecological_contrasts rather than choosing a best scenario.

## Insect side (kept separate)

- Apennines: 19 plots/8 species/50 positive acoustic plot×species rows, concurrent four insect-order counts and measured canopy openness, previous matched source. Four arms use actual counts; external European order body-length priors, not measured local prey sizes. Openness converted to arbitrary obstruction index, unlike GEDI PAVD; layers native. No climate score. Food-only has no within-plot species variation. Central centered MSE .11080 food, .11111+D, .11042+C, .11072+D×C. Essentially no independent support for stage addition here. Plot-mean acoustic activity isn't vertical occupancy or feeding. 
- BDFFP: 5 taxa with two heights (1.8,22 m), observed parasitoid-specific layer counts, 5 km GEDI, parent climate score; 40 rows, partial noncontemporaneous projection only. No independent matched bat diet or all-prey abundance. Bavarian lacks exact layer heights: no C or full-stage projection. Three forests cannot identify a general insect mechanism.

## Run and audit

`python analysis/forest31_stage_v3/analyze.py` (numpy, pandas, scipy). `python analysis/forest31_stage_v3/validate.py`. New public data extraction from downloaded source files: `python analysis/forest31_stage_v3/extract_public.py PATH_TO_RAW` (lxml/openpyxl additionally). Hashes of original retrieved bytes in inputs/public_receipts.csv. Base inputs and previously verified compact Cistrone/Logghe inputs retain hashes in PARENT_SHA256SUMS. Whole results and support registry materialized; no external download is required to reproduce the analysis from the branch.

## Manuscript boundary

Demonstrated: the forest climate × documented food model can be structurally decomposed into separate independent acoustic-localization and post-detection mechanical-access indices. Resource-based partitioning survives tested access scenarios; wing parameters independently associate with a measured locomotor performance metric. Not demonstrated: trait-based prey choice, true D or C as probabilities, causal allocation into heights, new global insect resource support, or transferable stage calibration. Missing same-forest contemporaneous prey quantities, fruit phenology, source levels/echo strengths, behavioral detection and cross-species capture outcomes remain essential. This PR adds a reproducible hypothesis module without replacing PR192's supported empirical conclusion.

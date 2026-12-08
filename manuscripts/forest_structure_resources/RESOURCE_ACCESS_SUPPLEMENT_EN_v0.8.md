# Resource access, sensory context and conditional vertical function — v0.8 supplement

8 December 2026 JST. The [source ledger](RESOURCE_ACCESS_LEDGER_v0.8.csv) pins 24 original reports under 23 evidence IDs. These are retained analyses, not new field observations, new fits, independent biological replications or a systematic meta-analysis. The v0.4 supplement, v0.5 field provenance, v0.6 context and v0.7 lineage supplements remain authoritative for their endpoints. PCC10C corrected body masses remain authoritative. Different responses, cohorts and units are not pooled.

## S8.1 Geographic food identity versus local placement

The existing macro food-geography result (v0.7 Results 3.2) is the strong regional prediction component. The subsequent source-specific comparisons ask different questions. A documented food list and native botanical-area mask do not measure local ripe crop, detection or acceptance. All sources and score references below are pinned by RA IDs in the ledger.

**RA01 (IPS6; Cistrone archive).** Three admitted diet species (Barbastella barbastellus, Nyctalus leisleri, Pipistrellus pipistrellus), 16 plots, 37 species–plot rows, nine unique stand metadata signatures, nominally two nights per layer. Neither matched effort nor independent stand identity is calibrated. Fixed donor cutoff 5, beta .5, local threshold 1; equal plot weighting. Common log-odds error is the squared mean error across observed species in the plot; centered error is residual mean squared error after that mean is removed. Both components use the same observed scoring roster.

| Model | Common MSE | Centered MSE |
|---|---:|---:|
| Original no-prey baseline | 3.346655 | 1.394645 |
| Forest-average prey | 3.057896 | 1.089404 |
| Plot-specific prey | 3.319520 | .788642 |

Plot-specific vs forest-average: centered gain 27.608%, common gain −8.556%; rank 62.5→77.083% (baseline45.833%). Donor cutoff10: centered 1.664580→1.146745→.835152; common 3.146052→3.289436→3.529156. Across 24 fixed donor/beta/local threshold/weight combinations, local vs average improves center and rank and worsens common; 16 support-eligible comparisons give centered gain13.427–59.716%, common −19.505 to −1.640%, rank +5.556–28.571 pp. Local vs original baseline center improves only 14/16 eligible comparisons; the broad gate fails. Threshold10 local support fails. No new fit or independent forest, true prey intake, same-night prey matching, local clearance or actual flight-height mechanism. Evaluation uses observed taxa; not a standalone prospective predictor.

**RA02 (IPS7B).** Thiel et al. 2024 (DOI 10.1002/ajb2.16303, Zenodo 10.5281/zenodo.10527420) camera workbook. Bat-group 45 plant-stratum keys/15 IDs; 36 numeric valid rows, 9 missing, two literal zero-visit rows. 12 multi-layer plants, 33 cells, 7,323 visits after filtering. Source number of camera plants and numeric visit totals not fully reconciled with paper. Conditional stratum CE for hour-only E=.806737, height H=.785175, fixed flower-count F=.890743, learned count R=.819672, height+learned count HR=.786866 (ridge .1). H→HR gain −.001690, 6/12 plants; weaker penalty .01 positive average but deletion crosses zero; all-three-layer subset negative at all penalties. Camera counts are group-level visits, not species or independent animals; flower count not actual nectar. Nets near flowers 66/89 nectarivore captures vs 6/38 control, already described by original article; effort not measured by height. Nectar table and camera keys do not exactly join. No joint field resource/shape effect.

**RA04 (FRST1; DOI 10.1111/1365-2656.13339).** One-population radio tracking: 10 animals, nine defined areas, 566 recorded positions, 30 positive animal-area rows. Original zero convention used for source table, not assumed absence. Whole-individual AND both target areas held, 202/360 comparisons eligible: uniform U .693147, trait model T .738034, resource identity G .730217. T−G gain .007816, 5/10 animals; area-pair weighting negative, both resource models worse than uniform. Individual holdout within same areas G improves T by1.93%, cannot rescue. "Vertical" in source indicates standing orientation, not feeding altitude. No inferred fruit mass, energetic gain, real habitat availability or matched height.

**RA05 (VRA).** Source-matched documented food overlap and capture baseline height: 1,282 focal-alternative-area rows, 15 species, 89 distinct pairs, 26 areas, six groups. 188 informative focal-area blocks/3,826 non-tied alternative comparisons. Signed concordance .114455, near-minus-far food Jaccard .028189; genus-conditioned permutation mean .173337 and upper rank .8375. Within-genus alternative comparison sparse and negative, no Old World exact pair support. No claim that vertical affinity identifies interchangeable food carriers beyond lineage. Actual joint feeding at the same height not observed.

## S8.2 Resource quality, sensory choice and temporal access

**RA03 (IPS8B).** Muchhala & Serrano 2015 DOI 10.1371/journal.pone.0136657; Dryad 10.5061/dryad.tm361, 12 individuals (6 Anoura caudifer, 6 A. geoffroyi), assigned scents, both simple and complex backgrounds, 48 twenty-choice trials/960 repeated choices. Original study's main result already known, new retrospective whole-individual-out forecast is distinct. Simple 248/480 versus complex 330/480 scented first choices, difference +17.083 pp, 10/12 animals positive. A. caudifer +14.583 pp, A. geoffroyi +19.583; each 5/6. Banana +7.917 pp, sulfur +26.25 pp. Paired sign-flip symmetry reference30/4096=.007324; conditional stratified bootstrap change +10.417 to+23.333 pp. Not an independent randomized treatment/order verification. Fixed whole-individual-out CE N/I/S/B/C/BC/BS=.693147/.674130/.676679/.661336/.672422/.655423/.666693. Background over pooled I gain .012794, 8/12; joint scent/background over B gain .005913, 7/12. Both species positive in these aggregate diagnostics; background×scent increment alone over additive not consistent across both species. Reciprocal species transfer gains .018779 and .009933 but latter only3/6 and deletion crosses zero. Species-specific prediction not established. This measures cue choice, not detection range, absolute activity, resource amount or height.

**RA08 (IPS15B/C).** Whitehead, Obando Quesada & Bowers, DOI 10.1111/oik.02210, Dryad 10.5061/dryad.br022. Previously observed amide effects, new conditional forecasting. Literal primary 71 admitted cage rows; 69 removal rows/28 date blocks, 41 conditional-consumption rows/24 blocks, 67 integrated consumed-length index rows/28 blocks. Repeated animals in a cage are not independent. Two duplicate IDs omitted, 12 suffix IDs rejected by strict original parser and admitted in fixed post-result sensitivity. Integrated index is treatment-control normalized consumed length per offered fruit, not absolute energy or mass. At primary penalty .1:

| Endpoint | Additive TS MSE | Species×compound X MSE | Reduction |
|---|---:|---:|---:|
| Removal | .176519616 | .163352101 | 7.4595% |
| Conditional consumption | .043120491 | .044575763 | −3.3749% |
| Integrated | .118061921 | .110045964 | 6.7896% |

Integrated primary passes at all three fixed penalties; removal majority-date gate fails at .01. Suffix-ID sensitivity: removal .146714578→.131555985; integrated .108285509→.096075409; conditional .04271305→.04150363. Mean gains not robust to every majority-date criterion, conditional direction varies. First-choice support stop. Separate no-choice dose trial 7 C. perspicillata, 28 valid records: mean offered length consumed at 0,.1,1,2 times normal extract=.554872,.663101,.367100,.236705. High-control difference −.318168, 7/7 lower, paired symmetry reference2/128=.015625. Held-bat intercept MSE .0562509 vs linear dose .03298295 (41.37% improvement); not strict monotonicity (low dose above control), universal species response or field altitude. Chemistry changes acceptance conditional on offered resources; no transferable field coefficient.

**RA09 (IPS16).** Santana et al. 2021 DOI 10.1098/rspb.2021.0312, author archive and Zenodo 10.5281/zenodo.5068213. Pooled annual positive-sample diet percentages for same La Selva source network, not absolute intake or independent observed abundance. 18 named complete plants primary. Duplicate chemical column names retained as distinct positional signals without assuming distinct molecule identity; duplicate-exclusion sensitivity. A=plant phylogeny+abundance; VC adds volatile summaries and Hellinger raw profile. I is a simpler species-intercept comparator for differential response.

| Whole-plant primary | A | VC | I (where relevant) |
|---|---:|---:|---:|
| Common MSE |1.119419|.899055|1.064107|
| Centered MSE |.072513|.061850|.0599995|
| Total MSE |1.191932|.960905| — |

Common gain19.6855%, centered gain14.7052% vs A, total19.3825%; 95.384% of absolute A→VC improvement is common. Common majority 9/18 fails; centered VC worsens vs I by3.084% MSE,10.83% MAE. VC common + I species deviation total .959055, slightly better than full VC. Eleven phylogenetic tree blocks held: A→VC common +30.203%, center +9.683%, but center vs I −7.906%. Across72 fixed settings, common vs A MSE improves62, centered vs A47, centered vs I only20 (both MSE/MAE10). Not 72 independent studies. Stronger regularization may help in a subset, not selected. No realized differential height prediction or direct field validation of amide dose.

**RA06 (IPS11B).** Verified Itu restoration source: 167 trees, 4,008 tree-months, five focal taxa, complete 24 months. Cecropia pachystachya ripe fruit observed every month in both years, mean observed ripe-tree fraction .332222/.351111, same-calendar profile r=.033182. Ficus guaranitica 10/12 months each year, fractions .051136/.081439, r=.034604. Three other focal Ficus taxa have zero ripe scores in these monitored young plantings only. Held-other-year comparison annual CE .223745 vs month .264879 (+18.384% error), MSE .0227074→.0243358. Both directions worse, active-species sensitivity same sign. Repeated trees age; calendars sparse, no general conclusion against seasonality. Exact food matching sparse; prioritized resource taxa not found. Separate La Selva Piper summary gives durations not measured monthly supply.

**RA07 (IPS12/B).** Expanded complete restoration data 587 trees, 14,088 observations, 16 plant taxa. No admitted bat-specific complementarity portfolio: only C. pachystachya observed fruiting among exact modeled food matches. Community ripe fraction CV² .125177/.132173 vs independent-phase .106779/.105937 for two years; not evidence of actual bat buffering. Separate Bentos et al. 2008 (DOI 10.1177/194008290800100303) published mean ripe-fruit phase and resultant length, 13 pioneer taxa/three sites in one Amazon landscape. Two bats share exactly the same two linked plant taxa (C. sciadophylla and V. cayennensis), phase separation 99° (3.3 months); equal-weight squared resultant relative to independent-phase reference .843623 (−15.64%). This is one resource pair, not two independent tests; selected weights and first harmonic, not total actual fruit availability, absence of bottlenecks, or compensation. Six bat-dispersed plants jointly ratio1.021552. No measured crop mass or matched use at heights.

**RA10 (IPS13).** Yoh same campaign as PCC11, original pass-count reconciliation; this analysis conditionally uses recorded taxon zero when other taxa are explicitly recorded in that detector-context, not a zero for absent detector-context or a calibrated nondetection. This is a different endpoint than PCC11's four-positive-record rule. 72 candidate points,36 with four represented layer-season contexts, 39 label-transect contrasts/10 named labels at min10. 2013 dry vs 2014 wet confounds season and year; some directions repeat (P5 +1.829764, EB −1.298459, SB −1.312981, all four transects same sign). Whole-location holdout MSE no shift Z2.454193, common G2.328053, species S2.475062; only1/4 transects improve S vs G. Greensboro 512 matched nights,50,306 identified passes,7 species/27 species-year contrasts at min10; held-year Z2.510615 G2.264106 S2.522629. Forest sites differ horizontally and by detector height. Both species-specific magnitude-transfer tests fail; not evidence for a universal common seasonal shift. No actual ripe resource data or calibrated detection.

**RA11 (IPS14).** Amanã original fruit survey pooled plant identities; layer labels inconsistent in source extraction and PDF screenshot failed. Alternative interpretations yield opposite illustrative seasonal fruit ratios; neither selected. No measured resource-height coefficient. Do not turn alternative digitization into verified measurements. Earlier PCC8 sampled moth-size results and fruit-size source limitations remain separate. All local source reviews bounded, not evidence that raw data are universally unavailable.

## S8.3 Acoustic differences, height use and feeding attempts

**RA12.** 12 Neotropical forests/13 conditions,28 taxa,1,589 upper and3,591 lower captures. Mean log-bandwidth difference within same layer .6444 vs .6141 under fixed species and layer totals, +4.9%, Holm p=.008; min10 .5454 vs .5176. Post-outcome size/tree-conditioned trait simulation reference interval −9.0 to+9.7% and p=.419; proportional record-layer weighting yields −1.1%. No general acoustic displacement or competition effect. The bandwidth vs upper-fraction gap test does not improve capture prediction (13 forests .0476→.0487) and acoustic support is weak (8 forests .0647→.0619). Not a causal method comparison.

**RA13a/b.** Reconstructed 11 forests,39 taxa,136 rows,6,319 captures; AR/PF log correlation −.752438. Exact original model code not recovered; original +.84 AR and −.52 PF×profile are not verified reproduction results. Primary pinned reconstruction AR +.497 (p=.0969), PF −.129 (p=.5648), AR×profile −.184 (p=.3300), PF×profile −.3829 (conditional SE .1669, interval −.7101,−.0557; Wald p=.0218; trait-bundle permutation p=.0196). Uncapped PF×profile −.4520. All11 forest omissions (−.4304 to−.2805),8 genus omissions (−.5925 to−.3355) and two vegetation definitions negative; not significant in all conditions. Phyllostomidae −.4127, fruit-majority −.4332; cannot infer direct ecology from within-family subset. Acoustic roster has no Phyllostomidae; joint common 8 taxa rank deficient. No independent method replication, no calibrated net avoidance, no generalized local-cover response.

**RA14.** Four existing archive overlap panels: Nouragues time 7 taxa/17 pairs r=.424; Itaya time12/66 r=.058; Itaya plant11/55 r=.015; Salto plant9/36 r=.127. Negative alternative unsupported (individual directional p .9154/.7401/.5351/.6294, Holm1). Specific pairs may differ in food or time, not evidence of a universal compensation among axes. Neither joint stable coexistence nor demography measured.

**RA15.** Feeding buzz indicates attack attempt, not prey captured. Nouragues green tower P. kappleri below/above canopy 0/227 and10/64 buzz-positive passes; S. bilineata 3/69 and172/843; red tower S. bilineata99/701 and1/48. Between-tower heterogeneity matters. Adding other-species previous buzz count to held-night forecast .69554→.69602, 4/9 nights improve; after ambiguous files excluded .70447→.70783. Other landscapes lacked cue variation within eligible comparison sets. No generalized cue facilitation or interference law. Do not treat transit, buzz and successful feeding as interchangeable.

## S8.4 Conditional geographic resource-carrier metrics

**RA16.** Fixed global documented food lists, 10 plant-food bats, 481 parents/18,496 fine cells, ≥5 bats per cell. Mean shared fraction52.30%, mean225.17 food labels per parent. For each shared label, planar carrier probabilities p and conditional layer probabilities p(h) use archived relative H and q. N2 = inverse planar Simpson concentration; N3 = inverse layer-mass-weighted conditional Simpson concentration. Because p=E_h[p(h)], C3−C2=sum_i Var_h(p_i(h))≥0. This is an exact identity; it does not show observed loss of ecological function. N2 3.099848 and N3 2.687746; mean label-specific proportional reduction12.467719% (not ratio of averages). Equal-H12.3102%, genus13.3702%, ≥2 source labels14.7194% on different six-taxon support; fixed q0 13.6913%, full minus fixed −1.2235 pp (408/481 parents negative), changes sign under common intercept −1. Shared food pair same-layer overlap .525063 vs conditional uniform q-label expectation .520477, nonrobust sensitivity. Fixed-list result does not include local flora.

**RA17.** Different native-list cohort: nine bats,475 parents/18,337 fine cells/12 botanical areas, minimum3 accepted food IDs and80% name match, ≥5 bats per cell. Native checklist retention .488176 of labels and .481634 shared labels. Average label inventory global/native172.863/84.461, shared81.554/39.301. Among shared labels N2 2.631519→2.837576 (+7.830%), N3 2.321020→2.499129 (+7.674%). For any retained plant its bat set and weights are unchanged; this is selective retention of different labels, not enhancement of local shared use. Two-reference restricted six-bat roster N2 −.023%, N3 −1.553%: increase not robust. Mean label-specific vertical reduction global10.44485%/native10.42880%; difference −.01605 pp. Decomposed carrier-count mixture +.44930pp and within-count identity −.46535pp; sign sensitive. Fixed q0 native11.48764%, full10.42880%.

| Summed effective carrier-label inventory | Global-list planar baseline = 100 |
|---|---:|
| Global-list planar |100|
| Native-list planar |50.9091|
| Native-list layered |46.6180|

Geography 49.0909 index points, further layer conditioning4.2912, combined53.3820; vertical loss8.3691% relative to native planar inventory. Distinct from mean relative loss among shared labels. Combined area means43.03–78.86%; equal-area60.6232%, contemporary checklist47.9599%. Uneven areas, no spatial iid inference, not measured service capacity, feeding or actual local plant occurrence.

**RA18/19.** Single modeled carrier deletion and worst-layer endpoint. Native nine-bat roster same as RA17. Maximum planar loss42.938%, upper39.091%, lower46.785%, worst community layer46.797%; +3.859pp vs planar compares different maximization endpoints, not new complete link loss. Mean worst complete documented label loss29.450%, same support in 2D/3D because q in (0,1). C. perspicillata planar winner everywhere, worst-layer98.509%; top mismatch1.491% weighted fine cells (equal-area7.378%). Upper/lower mismatch10.572% all labels. Shared-only removes degree-one labels, changing denominator: planar max30.425%, worst layer39.228%, planar/worst-layer mismatch18.611%, upper/lower96.035%. Source-filter sensitivity ≥2 distinct RefCodes per link (not necessarily independent campaigns): six bats,464 parents,18,155 fine cells,11 areas; mean shared labels8.89 vs39.30; upper/lower mismatch41.889%, equal-area55.305%, planar/worst-layer .431%. Primary fixed/shift and current-checklist sensitivities retain high upper/lower mismatch but strict link-source gate fails. No universal distinct keystones. Ficus focal carrier examples reuse identical modeled carrier sets and often single-reference links; not independent ecological confirmations. Direct observed gap bridge 18 complete documented co-recorded pairs/8 bats/4 forests, minimum20 training pairs not attained. No mass/wing/voice trait attribution. Resource networks not contemporaneously co-located with field captures. Do not infer species indispensability, actual compensation or conservation ranking.

**RA20 (IPS9).** Fixed archived q includes traits, diet and structure; not independent physical access. Nine bats/475 parents/18,337 fine cells/12 areas,570,178 pair-cell instances. Bound the unknown upper fraction t of a plant resource; shared resources use same t across carriers, equal within-bat label weights. Hypothetical species-specific upper/lower odds multiplier D. Calculate strict pair ordering holding over the selected feasible domain, not probability or confidence. 

| Assumed domain | Equal-parent robust pair order |
|---|---:|
| t [.25,.75], common resource coupling, D fixed |41.2258%|
| t [.25,.75], uncoupled, D fixed |30.7890%|
| t [.1,.9], coupled, D fixed |9.8866%|
| t [.01,.99], coupled, D fixed |0%|
| t [.25,.75], D in [1/1.5,1.5] |21.7983%|
| t [.25,.75], D in [.5,2] |13.4945%|

Primary interval width .369088, equal-area robustness38.0537%; strict link roster51.0961% (different support). Coupling narrows feasible uncertainty mathematically, not a tested sensory mechanism. Distinct pair extrema need not be simultaneously feasible. No calibrated fruit height, amount, phenology, acceptance or detection. Use as conditional measurement-priority tool only.

## S9.1 Vertical functional diversity: scenario envelope and field check

**RA21 (FD33-W).** Fixed 18 taxa/10 training forests/59 species-condition rows,3,267 captures; 17 mapped taxa,616 parents,35,109 native profiles,9,882 incidences and21 exact rosters. Horizontal weights equal range-positive membership; original climate score unavailable for that run. Physical wing domain log AR/WL, secondary digit domain, no acoustic/diet domain here. Fixed common upper shares w=.25,.5,.75; unknown absolute intercept. Z uniform, K phylogeny, W K+FL/mass+AR/WL, D K+FL/mass+digit, WD both, C D+centroid×K/FL/mass, I C+centroid×digit. Between-layer fraction based on Rao gamma, not upper-minus-lower alpha. 

| Physical FD median between-layer fraction (%) | w=.25 | w=.5 | w=.75 |
|---|---:|---:|---:|
| K |5.8494|4.271090|1.9544|
| W |19.0713|10.546388|4.4747|
| D |18.6151|10.007007|4.0681|
| I |19.3808|11.136539|4.8351|
| Six-model cellwise median range (pp) |14.0265|7.287162|3.0103|

At .5 WD10.441733,C11.093355,Z≈0. W vs D Spearman .999894 and top-quintile Jaccard1, D vs I .137166/Jaccard .198556. All six nonuniform scenario top sets intersect55 cells, union277. Across all w and models intersection23/union616 (physical; skeletal22/616); ties included. Conditional physical upper>lower alpha in615/616 cells across all nonuniform models/shares, skeletal522/616; not empirical confirmation. Median full physical envelope17.81713pp, not biological uncertainty interval. Support-limited mapped rosters, no true occupancy.

**RA22 (FD34-W).** 53 exact measured physical taxa matched field roster, 144 rows,26 candidate panels. Effort-adjusted observed q; p_U normalized q, p_L normalized (1−q). Rao D squared scaled log wing distance /2; gamma equal-species Rao. Delta=100(Q_U−Q_L)/gamma. Permuting q over a fixed roster has expected Delta=100 n/(n−1)(sum p_L²−sum p_U²), not necessarily zero. Thus upper/lower concentration alone can make raw alpha contrast positive. The expanded non-donor estimates:

| Setting | Capture forests | Capture Delta / excess | Acoustic forests | Acoustic Delta / excess |
|---|---:|---:|---:|---:|
| Primary |4|12.4169/−2.5622|5|18.7046/19.7122|
| >=10 |2|59.967/21.988|5|−8.257/−3.528|
| Raw share |4|5.189/−3.143|5|18.705/19.712|
| Jeffreys |4|1.288/−5.005|5|16.686/17.403|
| Balanced w=.5 |4|−4.749/−4.749|5|13.602/13.602|

Primary expanded capture3/4 raw positive,1/4 excess positive. Acoustic omit Thayatal gives Delta−2.2977/excess−2.7221; large positive point depends on one forest. Original 18-roster non-donor capture only2 forests, Delta8.6351/excess.2492; acoustic support stop. All-280 scale one positive acoustic setting not primary rescue. No non-donor primary robust direction. The scenario q model is not calibrated by these observed comparisons.

**RA23.** Separate mapped functional beta-geography: broad 264 mapped wing species,192 contributing; 2,332 adjacent replacement edges. Joint122 mapped,96 contributing;1,544 edges; four regions. Response trait centroid displacement of normalized signed range-roster composition changes, not layered FD. Conditional within-genus trait vector permutation reference: broad wing climate/vertical and joint call-vs-wing specificity Holm p=.6354 each. All primary regional and spatial predictive gates fail; stricter joint coverage reverses sign. These are distinct from within-cell Rao alpha/beta. Do not conclude uniform absence of environmental sorting.

## S9.2 Disposition

The primary additions are original macro resource-carrier and identifiability metrics, plus source-specific ecological evidence separating amount, location, sensory context and acceptance. The latter are small or single-landscape studies and do not jointly validate the atlas. Conditional scenarios are algebraic and useful to assess what could be lost by collapsing height, not measurements of ecosystem function. Primary and sensitivity failures, source ambiguity and lack of matched local resource and detection data remain. Existing source corrections, no new fits, no independent field data, no operational SDM or main promotion. Full 118-entry historical coverage and final journal-length selection are still unfinished.

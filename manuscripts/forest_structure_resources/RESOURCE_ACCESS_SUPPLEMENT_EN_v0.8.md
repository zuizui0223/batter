# Resource identity, sensory access and layer-conditioned diversity — v0.8 supplement

8 December 2026 JST. Outcome-aware integration of 30 original source reports under 24 evidence IDs, indexed with immutable commit, path and blob in [RESOURCE_ACCESS_LEDGER_v0.8.csv](RESOURCE_ACCESS_LEDGER_v0.8.csv). No new ecological fit. The v0.7 lineage supplement and v0.6 PCC supplement retain their original endpoints. Reused range maps, trait compilations, bat layer records, botanical checklists and source campaigns are not independent replicates. Published experimental outcomes were known; added conditional prediction and source audits are the independent analytic contribution, not newly observed animal responses.

## S8.1 Geography of documented resources: occurrence opportunities, identity and coverage

**RA01 (MR1).** Same held-area support as B58H/B59C, 14 New World bats/11 folds and 34 Old World bats/10 folds. Original environment CF includes climate, NPP, FHD, RH98, horizontal entropy, between-column JS and geography. Add first three training-only PCs of Hellinger-transformed area-average 16-layer foliage profiles, retaining fixed ridge .05. They capture approximately 98% of that transformed profile variation, not all possible environmental information.

|Matched MSE increment|New World gain / improving folds|Old World gain / improving folds|
|---|---:|---:|
|R given CF|27.1272% /9 of 11|9.2746% /9 of 10|
|R given CF and profile|24.0229% /10 of 11|10.2973% /9 of 10|
|Profile given CF and R|−5.8924% /4 of 11|4.8926% /4 of 10|
|Profile given CF|−1.5658% /5 of 11|3.8083% /3 of 10|

Both resource increments with profile adjustment pass the original recurrence screen and all leave-one-fold aggregate means positive. Old World variable-range 20-species sensitivity +10.4337%. Profile increments fail. Geographic response is mapped range fraction; R is native botanical-area overlap of documented partners, not abundance or actual occurrence of ripe resources. Two source cohorts share range/environment pipeline. No new causal p or claim that vegetation is biologically irrelevant.

**RA02 (resource identity resolution).** Same B63B source, 14 bats, 42 distinct pairs, 90 comparisons, 26 site/source labels, four broad groups. Let T be observed recorded-food composition TV, A the absolute correct-vs-swapped external-list score difference, d signed score difference. Species-level T/A/d .450733/.038455/.010894; plant genus .281937/.054378/.012121; family .274982/.059863/.018659. At genus level A/T=19.29%; one single-pair broad group has 25% weight; leaving group 80 out changes d to −.008279. This diagnoses low portability of exact external identities even where recorded composition differs, not low biological differentiation. Earlier strict size/genus identity null has only two permutations, minimum theoretical p=.5; no newly fitted p-value.

**RA03 (B58R).** 25 mapped bats, 249 pairs, 1,460 pair-area rows, 27 botanical areas/six broad groups. Shared/private retention primary has 1,018 eligible rows/156 pairs but six groups below frozen eight-group minimum. Descriptive weighted opportunities: originally no recorded shared food .206142; new zero after geographic restriction .099999; total .306141. Among initially sharing opportunities with nonempty regional lists, .125966 lose all shared labels. Jaccard increases .552646 of weighted opportunities, decreases .238714, unchanged .208639; mean difference +.047009. Equal-pair conditional loss .154518; Jaccard +.043901. Geographic filtering can concentrate retained common labels while removing all shared labels in other opportunities. No generalized increase in actual resource overlap or competition; no primary test passed.

**RA04 (MR3/MR7).** Wing-distance correspondence with geographic food-list disparity is limited. New World 10 bats/41 pairs and Old World five/four; trait-complete coverage about half original co-mapped pair weight. New World primary held-region MSE .0203442→.0197579 (2.8821% reduction; 4/5 groups, all deletion gains positive); after full-list distance adjustment +1.1019% with negative deletion minimum; genus-disjoint transfer lacks support. Fruit-width comparison to known same-genus regional resources: 84 novel links/9 New World bats/6 groups, nine links/two Old World bats/four groups; conditional distances .261782 vs .355187 and .577345 vs .589380 (26.30%, 2.04% reductions) with only 47.30%, 23.65% taxonomic-domain weight coverage. Both miss >=10 bats and >=80% coverage. Stricter breadth/popularity matching New World 33 links/five bats yields 3.03% reduction; not stable. No inference of access modes, true substitution or crop height from these traits.

**RA05 (MR10–11).** For the MR10 focal recorded-food coverage endpoint K, compare top sets of candidate partners across supported botanical areas. Ties counted explicitly; strict switch means disjoint maximizing sets, not any change in ranked identity.

|Scope|Informative cases|Focal bats / strata|Original weight retained|Strict switch|Best-case loss (pp)|
|---|---:|---|---:|---:|---:|
|Within New World|397|24/6|92.755%|1.620%|.4968|
|Within Old World|125|5/3|44.122%|3.636%|.4920|
|Archived cross New World|1315|16/15|79.322%|4.237%|.9953|
|Archived cross Old World|48|3/1|9.722%|0|0|

New World within-group 43.921% weight has a top tie at either endpoint. Jaccard gives 29.722% disjoint top sets on the same 397 cases, versus 1.620% K; denominator and objective matter. In MR11 restrict to candidates common to every included area in a focal-by-broad-group cohort. A local optimum is maximum within that common pool, not among all locally available partners.

|MR11|Informative cohorts|Focal bats|Joint optimum weight|Mean local max K|Best fixed mean K|Original weight retained|
|---|---:|---:|---:|---:|---:|---:|
|New World|52|20|93.0%|77.374%|77.088%|60.000%|
|Old World|8|5|90.0%|46.367%|45.958%|23.611%|

New World 49/52 and Old World 7/8 raw cohorts have a common maximizer. Mean regret .2856/.4087 percentage points; mean minimax 1.0042/2.0000 points. Representative sensitivity New World 36 cohorts/12 focal bats/5 groups retains 31% source weight, joint optimum weight96.667%, best fixed mean68.224%; Old World only two cohorts/two focal bats. Small focal food lists are common. No claim about compensation, equivalent service, full resource coverage, or universal optimal species.

## S8.2 Realized resource acceptance and shared versus relative prediction

**RA06 (IPS6).** The Cistrone archive admits three species, 16 plots/37 species-plot rows, nine unique stand metadata signatures (not established independent stands); nominal two nights per layer, actual uptime not calibrated. No new fit. For a given plot, decompose squared log-odds error into common species-mean error and centered relative error, with equal plot weights. Primary donor cutoff5 and beta=.5:

|Prediction|Common MSE|Centered MSE|Rank agreement|
|---|---:|---:|---:|
|No prey|3.346655|1.394645|45.833%|
|Forest-average prey|3.057896|1.089404|62.500%|
|Local prey|3.319520|.788642|77.083%|

Local relative to average: centered reduction27.608%, common reduction−8.556%. Donor10 +27.172% centered, −7.288% common, +20.833pp rank. All 24 donor/beta/local cutoff/weight comparisons show improved centered and rank but worsened common component; 16 eligible comparisons centered +13.427–59.716%, common −19.505 to −1.640%. Local vs no-prey centered positive 14/16 eligible, original broad component gate fails. Different error components are not independent replicates. These recorded relative-placement gains do not establish feeding, actual heights, causality, same-night prey availability or portability to another forest.

**RA07 (IPS7B).** Thiel et al. source Zenodo 10527420. Four verified workbooks, 180 taxon-stratum camera rows; 45 bat rows across 15 plant IDs (paper says 14 monitored lianas; unresolved). 36 valid rows, two explicit zero visits preserved, nine missing omitted. Numeric bat total 7,494 vs reported 7,946; 7,410 with flower/effort fields, 7,323 in 12 positive multilayer plants/33 cells. Whole-plant held CE hour-only .806737, height .785175, flower-count-only .890743, resource model .819672, height+resource .786866; primary height-relative gain −.001690, 6/12, deletion crosses zero. Nine plants with three layers also fail. Camera visits not independent bats. Flower count includes stages not ripe nectar; no exact nectar-camera keys. Mist-net near flowers vs controls differs in nectarivore share (published contrast); no matched height effort. Do not impute effort or species-level allocation.

**RA08 (IPS8B).** Muchhala & Serrano source Dryad tm361, 12 individuals (six each Anoura caudifer/geoffroyi), six per assigned scent, both simple/complex background and two 20-choice trials, 960 choices. Original background effect already published. Observed 248/480 vs 330/480 scented-first (+17.083pp), 10/12 individuals positive; paired symmetry reference 30/4096=.007324 and stratified bootstrap 10.417–23.333pp. Banana +7.917pp, sulfur +26.25pp; species difference interval spans zero. Not 960 independent animals. New whole-individual-held CE pooled .693147, intercept .674130, background .661336, joint background/scent .655423. Increment +.012794 over intercept and +.005913 over background, original ridge sensitivity recurrence. Isolated interaction and species effects not robust; cross-species gains +.018779 and +.009933, reverse 3/6 with negative deletion minimum. No calibrated height-related detectability, flight cost or probability of resource access.

**RA09 (IPS15).** Whitehead et al. Dryad br022. Original chemistry effects known. 71 admitted strict cage rows, 69 removal rows/28 date blocks, 41 conditional consumption/24 blocks, 67 integrated normalized-length-index/28 blocks. Exclude duplicate and unresolved suffix IDs by frozen rule, suffix inclusion separate sensitivity. Date blocks no known year; cage group animals not independent; first-choice support stop. At lambda=.1 additive vs species×chemistry:

|Endpoint|MSE additive|MSE interaction|Relative gain|
|---|---:|---:|---:|
|Removal|.176519616|.163352101|7.4595%|
|Consumption conditional on both removed|.043120491|.044575763|−3.3749%|
|Integrated normalized consumed-length index|.118061921|.110045964|6.7896%|

Integrated primary passes three penalties (15–16/28 dates); removal majority criterion not universal. Suffix sensitivity 30 dates integrated +11.276% at .1 but exactly half wins at .01, conditional consumption changes direction. Integrated index is not absolute mass or energy. Separate seven-bat no-choice trial, 28 records, relative ripe-fruit extract doses 0/.1/1/2, mean fraction .554872/.663101/.367100/.236705; high-control −.318168, all seven lower, paired sign reference .015625. Held-bat dose MSE .0562509→.03298295 (41.37% reduction). Low dose exceeds control; not strict monotonic dose response or general species coefficient. Resource quality matters in this experiment, not measured height or field visitation.

**RA10 (IPS16).** Santana et al. 2021, La Selva published annual positive diet-sample percentages and plant scent/abundance/tree data. Primary 18 named complete plants (22 exact joined labels before abundance/morphotype restrictions); duplicate chemical header positional treatment and both-column exclusion sensitivity. No known unique molecule count of 249, no independent source removal of pooled diet components. Whole-plant held log1p response, lambda1: A=plant phylogeny+abundance; VC=A+VOC; I=training species intercept.

|Comparison|Common MSE|Centered MSE|Total MSE|
|---|---:|---:|---:|
|A|1.119419|.072513|1.191932|
|VC|.899055|.061850|.960905|
|I|1.064107|.0599995|not compared here|
|VC common + I centered|same VC common|same I centered|.959055|

Relative common gain over A 19.6855%, centered 14.7052%; common 95.384% of absolute total improvement. Common wins 9/18 so strict majority fails; center vs I worsens 3.084% MSE and 10.83% MAE. Tree-block-held center vs I worsens7.906%. Across 72 overlapping settings common vs A positive MSE62/72, full gate46/72; center vs I only20/72 MSE and10/72 both MSE/MAE. Duplicate exclusion similar. The same original diet source is used, not a new independent field sample. Cue quality informs shared attractiveness more strongly than a robust species-specific differential term on this endpoint; not measured vertical use.

## S8.3 Temporal variation and unresolved direct resource-height bridge

**RA11 (IPS11B/12).** Original ripe-fruit observations from Itu: 167 complete trees/4,008 tree-months, five named species; C. pachystachya 75 trees with fruit all twelve months, F. guaranitica 44 trees ten months per year, three Ficus cohorts zero recorded ripe scores during the monitored young-planting period, not species-wide absence. Held-year annual vs calendar month CE .223745→.264879, normalized ordinal score MSE .0227074→.0243358; month transfer fails. Expanded plant-community 587 complete trees/14,088 observations/16 taxa, ten active both years, twelve any year. Five of nine bats lack exact resource matches; four match only one observed fruiting resource. Bat-specific complementarity support stop. Plant-community ripe fraction CV² exceeds independent-phase reference by17.23%/24.77% in the two years. Separate central-Amazon published ripe-fruit mean phase pair (C. sciadophylla, V. cayennensis) is identical for two bat diets, separation99 degrees, normalized equal annual weights first-harmonic squared ratio .843623 relative to independent phase reference; same pair not two replicates, no actual temporal amount/feeding. It is conditional phase cancellation, not validated buffering or absence of seasonal bottlenecks. No new seasonal height model.

**RA12 (IPS13).** Yoh positive-record supported contexts only; 39 label-transect seasonal contrasts, ten labels (2013 dry vs 2014 wet). Whole-location MSE no shift2.454193, common2.328053, species2.475062; both locations worse for species model. Greensboro 512 matched nights/50,306 identified passes, 27 species-year contrasts/seven species at primary cutoff; held-year MSE2.510615/2.264106/2.522629. Common shift helps conditional prediction on these sources, species shift fails robustness. Distinct Greensboro horizontal detector sites and seasonal-year confounding; neither measures actual feeding height or prey availability. PCC11 strict no-absent-to-zero site pairing remains authoritative for its different endpoint. Here a missing taxon in a positive-record detector context is a zero **recorded label**, not a biological absence or verified equal effort. Do not conflate the two admission rules.

**RA13.** FRST1 original radio-tracking source one population, ten animals, nine defined areas, 566 recorded positions, 202 of 360 held individual+area-pair combinations eligible. Uniform/taxonomic/resource-identity CE .693147/.738034/.730217; both resource models worse than uniform, primary fails. Author zero-fill convention in this source, not observed resource availability. "Vertical" in source denotes standing, not altitude. Separate VRA cross-table test: 15 bats/89 pairs/26 botanical areas/six groups, 1,282 matched focal-alternative-area rows, 3,826 comparisons. Signed concordance .114455, conditional within-genus null mean .173337, upper reference rank .8375; not beyond phylogenetic grouping. No Old World exact support. Same resource lists and capture affinities do not identify joint local feeding. Source stops on direct crop height, plant identity, fruit quantity and species-level activity remain in earlier PCC8/10/11 records. No unmeasured heights replaced by vegetative plant height.

## S8.4 Acoustic traits and other realized-niche dimensions

**RA14.** Reconstructed capture model 39 taxa/11 forests/136 species-condition rows/6,319 captures; 20 normalized trees, audited mass, AR/PF correlation −.752438 on log scale. Earlier exact 39-taxon estimator not recovered. Use reconstructed main AR +.497 (Wald .0969), not earlier +.84; PF×profile −.3829 (SE .1669; conditional interval −.7101 to −.0557, Wald .0218); joint trait-bundle permutation .0196 (4,999 draws, two-sided |Wald z|). Uncapped −.4520, forest omissions −.4304 to −.2805, genus omissions −.5925 to −.3355, alternative profiles −.3412/−.3740. Phyllostomidae −.4127, fruit-majority −.4332; not all sensitivity significance retained. Profile is coarse PAVD contrast, not experienced acoustic clutter. The standalone report and reproduction are the same result. Acoustic comparison did not establish transfer; shared eight taxa full adjustment rank insufficient. No inference of absence of acoustic effect or net-avoidance bias.

**RA15.** In captures (not acoustically classified records) 28 taxa/12 forests/13 conditions, mean heterospecific log-bandwidth disparity within strata .6444 vs fixed species and layer-count reference .6141 (+4.9%, Holm .008); 9/12 forests higher. After conditional body mass/phylogeny simulated traits, reference central interval −9.0 to +9.7%, observed p=.419. Count-weighting rather than equal layers gives −1.1%. Thus weak reference exceedance is not independent evidence of sensory partitioning. Pair upper-fraction difference versus bandwidth ratio effect capture −2.83pp per doubling, p=.595 and held MSE .0476→.0487; acoustic +10.47pp p=.083 and MSE .0647→.0619 in distinct roster. Not a general causal rule.

**RA16.** Four time/food overlap correlations (Nouragues time .424, Río Itaya time .058, Río Itaya food .015, Salto Morato food .127) all positive, none passes negative compensation hypothesis. Examples may differ on time, food or height but not evidence of a global niche complementarity rule. Attack-buzz versus passage source Nouragues green tower P. kappleri lower0/227, above canopy10/64; S. bilineata green3/69 and172/843, red99/701 and1/48. Buzz indicates attempted attack, not confirmed success. Prior-night held cue model CE .69554→.69602, four of nine nights improve; many other source frames have no varying cue counts and transfer support fails. Do not treat acoustic bandwidth contrast as actual interference or feeding competition. Combined with PCC10–11 effort/non-detection limitations, these motivate separating recorded activity, attempted attack and realized feeding.

## S8.5 Joint food-height overlap and potential resource carriers

**RA17 (B58S).** Pairwise overlap coefficient O_H = sum_r min(p_i(r),p_j(r)) on equally weighted nonempty regional documented lists, not Jaccard. 1,402 pair-area rows/25 bats/249 pairs/27 areas/six groups; 58 rows with empty list(s) excluded, not biological zero. O_H weighted mean .149232518. With resource-conditioned height distributions and specified species marginal upper shares, optimize each pair over all feasible assignments (not simultaneous community optima).

|Stipulated margins|Separable point|Flexible pairwise lower|Flexible pairwise upper|
|---|---:|---:|---:|
|No height constraint|not specified|0|.149232518|
|Both .5|.149232518|.018804480|.149232518|
|Both .25 or both .75|not tabulated here|.028971221|.149232518|
|Opposed .25/.75|.114274439|.016672828|.144586927|

When both .5, 89.53% weighted opportunities individually permit zero joint overlap (including .30614 without shared documented label); among documented-sharing opportunities approximately84.91%. Not observed separation. Separate 10-bat wing subset O_H=.163914; hypothetical WL tilt with exact marginal K1 yields separable .159169, flexible .004979–.163914. Broadening arbitrary odds uncertainty widens envelope. Original synthetic sign bug corrected before empirical scores; 711 independent synthetic LP/vertex checks at max error2.22e−16. Do not use mathematical bounds as confidence intervals or assert pairwise extrema simultaneously realizable. No actual resource-conditioned height distribution.

**RA18 (IPS9).** Nine native-food bats/475 parent cells/18,337 fine cells/12 botanical areas, 570,178 pair-fine-cell instances (dependent). Fixed archived q is recorded-layer propensity, not independent measured access. For each resource unknown upper fraction shared across carriers vs uncoupled uncertainty; hypothetical species odds modifiers D are not estimated from RA08.

|Domain|Strict pair-order robustness (equal parent weights)|
|---|---:|
|Resource upper fractions [.25,.75], uncoupled|30.7890%|
|Same domain, shared resource identity|41.2258%|
|Shared fractions [.1,.9]|9.8866%|
|Shared fractions [.01,.99]|0%|
|Primary shared domain + sensory odds [1/1.5,1.5]|21.7983%|
|Primary shared domain + odds [.5,2]|13.4945%|

Mean individual interval width .369088; primary equal-area robustness38.0537%. These are stipulated domains, not calibrated plausible bounds, reversal probabilities or sampling CIs. Fixed-q and stricter references different support. Pairwise extremes not joint community solution. Shared identity can reduce uncertainty without identifying actual use.

**RA19 (global list).** Ten modeled food-linked bats/481 parents/18,496 fine cells, fixed documented plant sets, not regional availability. Shared labels mean reciprocal Simpson carrier N2=3.099848, conditional layer N3=2.687746, mean label-specific proportional reduction12.467719% (not ratio of means). Algebra: layer-weighted squared concentrations exceed pooled concentration by weighted squared deviations, so nonnegative loss is by construction. Fixed species q0 loss13.6913%, full12.4677%, −1.2235pp context difference; sign reverses under shift −1. Alternative equal-H12.3102%, genus13.3702%, two references14.7194% (different roster), common intercept shifts −1/+1 10.9089%/11.1810%. Shared-label pair overlap .525063 vs uniform-q assignment .520477, sensitivity sign unstable. No evidence food sharing determines height or ecological redundancy.

**RA20 (native-restricted).** Nine bats with coverage, 475 parents/18,337 cells/12 botanical areas; distinct roster from RA19. Native checklist label retention48.8176%, shared-label retention48.1634%; global mean total/shared labels172.863/81.554, native84.461/39.301. For retained shared labels N2 2.631519→2.837576 (+7.830%), N3 2.321020→2.499129 (+7.674%); selection of retained labels changes mean, not per-label interaction weights or resource sharing. Two-reference sensitivity reverses or eliminates mean increase. Global shared-label vertical loss10.44485%, native10.42880%, difference −.01605pp; cancellation of carrier-count mix +.44930pp and within-count identity −.46535pp. No robust reinforcement of vertical separation. Summed normalized effective carrier-label inventory global planar100, native planar50.9091, native layered46.6180; total reduction53.3820pp = geographic49.0909pp + vertical4.2912pp relative to global baseline. Native-only vertical reduction8.3691%. Checklist regional support is not local crop availability; nonnegative conditioning direction partly algebraic. No ecosystem function loss.

**RA21 (single modeled carrier deletion).** Same nine-bat support. Planar fractional weight lost equals layer-mass-weighted loss across layers; maximum-over-layers changes endpoint. Mean maximum planar loss42.938%, maximum worst layer46.797%. Complete label loss unchanged since 0<q<1. Planar and worst-layer dominant deletion identity differs only1.491% weighted cells; planar decision regret .0114pp. Upper/lower winners differ10.572%. Shared-label-only (degree-one excluded) maximum planar30.425%, worst-layer39.228%, planar/worst-layer identity disagreement18.611%, upper/lower96.035%, regret .364pp. Changed denominator; crossed reference/offset sensitivity not performed for shared-only. Specific Ficus labels share the same two-carrier set, so repeated numeric results not independent plant-specific evidence, at least one link single reference. No real species deletion, functional compensation, ecological keystone or conservation ranking.

## S8.6 Vertical functional diversity: scenario geography and recorded-layer validation

**RA22 (FD33-W).** 18 training taxa/10 forests/59 species-condition rows/3,267 captures, 616 mapped cells/17 taxa/9,882 incidences, only 21 exact rosters. Equal range-positive H weights are a separate scenario because original horizontal climate suitability was not available in local runtime. Fixed relative logits, common offset to stipulated upper mass w. Physical AR/WL Rao gamma on equal-weight pool, beta = gamma − w Q_U − (1−w) Q_L. No independent absolute layer share estimate.

|Model (w=.5)|Median physical between-layer Rao fraction (%)|
|---|---:|
|Uniform Z|0|
|Phylogeny K|4.271090|
|K + coarse traits + conventional W|10.546388|
|K + coarse traits + digits D|10.007007|
|Both WD|10.441733|
|D + centroid×baseline C|11.093355|
|C + centroid×digit I|11.136539|

Median within-cell nonuniform scenario envelope7.287162pp. W/D rank .999894 and top-quintile Jaccard1; D/I rank .137166 and top Jaccard .198556. Largest identical roster D constant10.007%, I5.7123–14.2329%, variation imposed by scenario. Upper-share sensitivities K/W/D/I at w=.25 =5.8494/19.0713/18.6151/19.3808%; at .75=1.9544/4.4747/4.0681/4.8351%; D .25/.5 rank −.311087. Across 18 nonuniform model-share settings physical top-quintile intersection23 cells, union616 (ties included); physical alpha upper>lower in615/616, skeletal522/616. These are conditional agreements, not empirical hotspots or CI. Unknown species-specific detection may extend uncertainty beyond this envelope.

**RA23 (FD34-W).** Upper-minus-lower **alpha** Rao contrast normalized by gamma, not between-layer beta fraction. q_i=H_i/(H_i+eL_i) uses nominal effort, not calibrated species detection. Null permutes q over fixed measured trait roster. For gamma=mean pairwise distance including diagonal zeros and n taxa, expected normalized contrast 100 n/(n−1)(sum p_L²−sum p_U²), so raw positive contrast can arise from differing layer concentration.

|Roster/method|Forests|Raw upper−lower pp|Expected pp|Excess pp|Positive excess forests|
|---|---:|---:|---:|---:|---:|
|18 capture all|11|17.8233|−6.5776|24.4009|7|
|18 capture non-donor|2|8.6351|8.3859|.2492|1|
|53 capture all|14|22.0553|.3628|21.6925|8|
|53 capture non-donor|4|12.4169|14.9790|−2.5622|1|
|53 acoustic non-donor|5|18.7046|−1.0076|19.7122|3|

53 taxa means overall physical field match, not every forest. Non-donor acoustic excluding Thayatal raw−2.2977, excess−2.7221; min10 non-donor acoustic raw−8.257, excess−3.528. Alternative scales or count treatments not uniformly supportive; primary non-donor robustness gate fails. Exact assignment mean analytic check; no pooled iid p or calibrated abundance. Do not promote modeled upper FD dominance to empirical ecology.

**RA24 (functional beta geography).** Broad measured wings 264 mapped taxa, 192 edge-contributing, 2,332 nonzero replacement edges; joint 122 mapped/96 contributing, 1,544 edges across four regions. Within-genus vector permutation preserves genus means, ranges and covariance, 4,999 draws; broad wing climate/vertical and joint functional specificity Holm p=.6354 all. Regional directions differ; richer support reverses some pooled contrasts. Buffered spatial gains all fail original criteria (wing vertical given climate only .30% improvement, joint call vertical given climate worsens). Potential mapped assemblage functional displacement is not measured layer-use FD. No general climate-versus-vertical trait specificity or SDM promotion.

## S8.7 Synthesis and remaining decisions

The strongest newly integrated regional result is food-geography prediction after profile adjustment. The strongest direct behavioral examples show context- and quality-dependent choice under existing experimental designs; their new held-unit forecasts do not establish cross-species, cross-forest or height-specific mechanisms. Relative placement and common displacement are empirically different predictive endpoints. Conditional joint-overlap and concentration calculations quantify identifiability and scenario consequences, not measurements of actual functional redundancy or conservation loss. No new causal mediation model. The 30 source rows are not 30 independent studies, and do not close the prior 118-item inventory audit. Do not promote unresolved genus-information numbers, unspecified vertical feeding preferences or uncalibrated scenario maps. Main, previous versions and operational SDM unchanged.

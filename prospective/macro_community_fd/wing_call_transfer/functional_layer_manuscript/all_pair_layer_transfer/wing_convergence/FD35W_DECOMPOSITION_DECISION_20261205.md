# FD35-W — exact geographic FD decomposition, 2026-12-05

**Decision: SCENARIO_ASSIGNMENT_DOMINANCE_BUT_OBSERVED_RADIAL_DIRECTION_NOT_VALIDATED.** Executed frozen protocol dd705c4055a8357511fdb4e5c84bd2fb2dede0dc. Parent FD33-W c5d7caacbde0165387b634ac6d74bb70915d3568 and FD34-W 32f18b1a479cc8edaf6a8d9deec0df13b0d0b442. Distinct from parallel branch FD34 on measured vegetation vs mapped potential dispersion. No new fit or observation, no claim of independent generalization. Fixed 616 cells, 7 allocation models, 3 total upper shares, 2 measured trait domains, 207522 archived species-allocation rows, 25872 recomputed FD rows. All source ZIP/member hashes verified; original FD33-W/FD34-W ZIPs are a597a5cd7e4c736a4b3c8ea71fcab89c0f896d75eef1e8b87fafda262817ed8e / d594fa32d818d0eb090cbe74bb90096a16c893bc81eb8c59793ce7fb0adbdaa5. Crane original exact intersection and 18 atlas trait values checked. No new species or spatial support.

## Exact identities
Equal species pool; x_i centered standardized traits, d=2, r_i=||x_i||²/d, gamma=2 mean(r), w=mean(q), v=mean((q-w)^2), m=mean((q-w)x), a=mean((q-w)r). In fractions of gamma:
- B=2||m||²/(d gamma w(1-w)), E_B=v/((n-1)w(1-w)), A_B=B-E_B.
- Delta=(Q_upper-Q_lower)/gamma=R+k B, R=2a/(gamma w(1-w)), k=(2w-1)/(w(1-w)).
- E_Delta=k E_B, A_Delta=Delta-E_Delta=R+k A_B.
E is exact random reassignment of the same q multiset, not observation uncertainty. R measures association with distance from pool trait centroid, not mechanistically measured specialization. At w=.5, Delta=R, E_Delta=0, and mean-separation term vanishes; upper alpha FD and between-layer FD therefore not interchangeable. Signed quantities may cancel or exceed 100 pp. Report below 100 times these fractions.

## Geographic results
Mean across cells, model D (digit-shape allocation; FD measured in physical AR/WL space):
| Assumed upper share | B | E_B | A_B | Delta | E_Delta | A_Delta | R | kB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| .25 |19.02880|2.48537|16.54343|75.64832|-6.62765|82.27597|126.39178|-50.74346|
| .50 |10.69067|1.85745|8.83323|70.81399|0|70.81399|70.81399|0|
| .75 |4.40631|1.04253|3.36378|57.43196|2.78008|54.65188|45.68180|11.75016|

D at w=.5, ratio of cell-mean A_B/B =82.63%, not cell-mean of per-cell ratios, not causal attribution. K mean B/E_B/A_B=4.50264/.90745/3.59519; W=11.02232/1.45494/9.56737; I=10.73985/1.99097/8.74888. Across all 18 nonuniform scenarios, both physical and skeletal A_B positive in 616/616 cells; abs A_B>abs E_B throughout in 608/616 physical and 561/616 skeletal. A_Delta positive throughout 616/616 physical and 612/616 skeletal. Physical R positive throughout 616/616, skeletal615/616. These properties are conditional on existing fitted allocations and assumed upper shares, no empirical confirmation.

Across-scenario tie-inclusive top-quintile intersection/union for physical B=23/616, E_B=20/616, A_B=17/616; B and A_B robust intersections overlap14 cells. Skeletal B=22/616, E_B=20/616, A_B=19/616; overlap19. The union is all616 in every case. Nonuniform setting envelopes medians physical B/E_B/A_B=17.81713/1.96867/15.88175 pp. At D w=.5 rank B vs E_B .99960, B vs A_B .99989, top sets identical. Near-identical ranks do not imply identical magnitudes. No independent-cell inference. All geographic variation in D arises between the 21 exact species rosters by construction; I w=.5 between-roster fractions B .21354, A_B .15750, R .31021, remainder within-roster context variation imposed by model. Largest roster 408 cells: D B/E_B/A_B constant 10.00701/1.76583/8.24117; I B 5.71230–14.23293, A_B 3.57860–11.68591. No structure-interaction promotion.

## Observed companion
Replayed all364 original support cases and220 scored panel-settings. Capture and acoustic separately; non-donor excludes all ten FD33-W training forests, not new independent field campaigns. Physical trait space, primary observed upper shares:
| Roster/method (forests) | B | E_B | A_B | Delta | E_Delta | A_Delta | R | kB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| atlas18 capture (2)|9.89840|7.95988|1.93853|8.63514|8.38595|.24919|-25.47874|34.11388|
| physical53 capture (4)|7.77183|6.02467|1.74716|12.41686|14.97901|-2.56215|-9.93259|22.34945|
| physical53 acoustic (5)|3.70157|4.27178|-.57022|18.70458|-1.00763|19.71221|19.42206|-.71748|

Critical distinction: although non-donor capture mean Delta positive, radial association R negative (0/2 atlas18 and1/4 physical53 positive), opposite all modeled physical cells. Positive Delta instead reflects kB with unequal observed upper shares and mean separation. Non-donor broad capture A_B positive in3/4 forests, but two eligible >=10 panels give mean -2.14309; not robust. Acoustic radial positive in3/5 and mean19.42206; leave-one mean can be negative (-3.78037); >=10 mean -6.97021. Acoustic mean A_B negative despite positive Delta. Balanced smoothed counterfactual R -17.33062/-4.74875/+13.60171 for three rows, not measured allocation. No claim of opposite universal mechanism: small, overlapping, retrospective field samples, nominal effort/detection confounding and different q distributions. Do not validate atlas by scenario agreement.

## Reproduction
Initial calculation completed but aggregation raised pandas DataFrame.any positional-axis TypeError. Fixed explicit axis=1 only, reran unchanged estimands. 327168 numeric checks, max FD archived fraction difference 3.553e-13 pp; 42 atlas, 175 observed and 6 synthetic exact-permutation mean audits, max 3.109e-15 in fraction; max roster SS identity error5.821e-11. Independent serialized-output readback212026 checks, max2.985e-13 (pp), plus hotspot/sign identities. Full reproducibility ZIP FD35W_geographic_FD_decomposition_20261205.zip SHA256 4687b7b6b255d944d64ea926778f32d31b448113e88dfbd9cc66c5232db8206a; CRC and all manifest members checked. Script SHA256 d27ee13f663ed163a13151a1b4166d28b93f771d2e04ddc9044407e2d3842dcd; map components a0af6842015b5079cf350ac7bd39c284ffa3b2a9d3ee93a9bbb27a3e930065ff; full receipt 3015083564922c7330e6ec1462f73aa9265e5cd7ac5259327b7d91e9d83a2212; readback56e4c14de0d3d5d7a300499222f879a7ad65af4f4b9f9d455530b30ed6e1ca09. ZIP delivered with code, maps, all outputs and source hashes; original archives required for replay, not redistributed.

Next distinct step: treat mean-trait separation and within-layer trait dispersion/radial association as separate empirical targets, not tune structure interactions on same old forest inventories. Need new species×height observations or source-disjoint occurrence-based macroassemblages with explicit observation model; no newly verified data in this step. Preserve all failed calibration gates. Main and operational SDM unchanged.

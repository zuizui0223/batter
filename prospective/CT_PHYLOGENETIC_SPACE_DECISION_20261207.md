# CT flight-space classification with dated phylogenetic covariance — completed decision, 2026-12-07

Parent 933f33b18c48dc3d9daf5235da474803eabce9d8; frozen exploratory protocol b56bdcefd31e29c9a56345a5d2e5dc4c1bd4565d; implementation 4f39b2c2b15bcb3c169ef3132e1791e5490c9605; workflow 4d7155228479fe180df374a7060020a04dced6d0. [Successful run 47824285731](https://github.com/zuizui0223/batter/actions/runs/47824285731), job 146646442397; [artifact 16061997778](https://github.com/zuizui0223/batter/actions/runs/47824285731/artifacts/16061997778), 790469 bytes, registry SHA256 828d84eac002d5e27e84d94c4ac07b9251d635aaae75f5d8690b456cad174991. GV8 pinned source cb52aa532bac30afc5cad23e975211cd1d5b27be and Git blob 585e17c6c507892754012fa1eb3ca315dd7e8d40; PHYLACINE release and dated member hashes verified by script, same 20 trees used in prior macro analysis. Original GV8 whole-family predicted probabilities and scores replayed to max error 6.661338147750939e-16. 5458 Newton fits accepted, max objective gradient 9.980712090129629e-11. Successful output log reviewed; full output ZIP bytes not independently downloaded in this turn. No new field observations. Retrospective, not independent validation of Orkney et al. morphology/ecology data.

## Support and estimand
61/62 exact eligible taxa, 12 author families, 14 open and 47 clutter; mormoops_blainvillii unmatched in dated translation and excluded without synonym imputation. Three mixed-label families remain (prior four), all 61 scored in primary whole-family holdout. All 33 coarse-complete taxa retained (10 families, 11 open, 22 clutter, two mixed families). Predict published exclusive foraging-space label, not realized flight height. L is average log D3/R and D5/R, S=log D3/D5. R is radius centroid-distance size proxy, not full anatomical forearm length. Dated Brownian correlation uses fixed matched-roster crown, 20 tree mean, 1e-6 diagonal numerical jitter. Fixed latent logit variance tau=.25/1/4, not fitted or selected. Train-only scaling, ridge on measured traits .1, whitened latent MAP effects, held predictions conditional on known tree but never held labels. Conditional integration sensitivity only accounts for residual latent effect, not full parameter uncertainty. This is phylogeny-aware prediction, NOT proof of phylogeny-independent adaptation or a conventional estimated-variance PGLMM significance test.

## Primary whole-family holdout (tau=1, mean tree)
CE smaller better. All rows on identical matched roster within column.

| Model | 61 species, species CE | 61 species, family CE | 33 coarse complete, species CE | 33 coarse complete, family CE |
|---|---:|---:|---:|---:|
| Training prevalence N | .597109 | .719120 | .708832 | .783033 |
| B, size (coarse adds mass/AR/PF) | .648726 | .769770 | .628903 | .629583 |
| LS, B + L + S, no phylogeny | .439413 | .486856 | .528583 | .503441 |
| P, phylogeny alone | .597078 | .690983 | .726606 | .763000 |
| PB, phylogeny + B | .659875 | .717743 | .649984 | .647938 |
| PL, PB + L | .520872 | .627418 | .646249 | .664497 |
| PS, PB + S | .555672 | .533105 | .539149 | .495155 |
| PLS, PB + L + S | .440243 | .464807 | .526492 | .501690 |

Primary PLS vs PB species CE gain .219632 (~33.3% lower), family CE gain .252936 (~35.2% lower), 11/12 family improvements. Coarse prespecified S increment PS vs PB .110835 (~17.1% lower), family CE gain .152783 (~23.6%), 10/10 improvements. Coarse PLS comparison also improves .123492, 9/10 families; do not replace specified PS with selected PLS. In primary, unadjusted LS is essentially as good as PLS (CE .439413 vs .440243); phylogenetic term does not materially improve classification once digits present. P alone is near N and weaker than digit models. Main mean-tree mixed-family AUC PB .385185 -> PLS .503704 (3 families); balanced accuracy .468085 -> .621581. Coarse PS mixed-family AUC .487500 vs PB .562500 (2 families), despite CE improvement. Coarse PLS AUC .650000, only two mixed families; no within-family generality. Previous GV8 conditional pair prediction failure remains and is not overwritten. Limited mixed-label support prevents interpreting across-family improvement as a universal within-lineage effect.

## Fixed sensitivities
PLS vs PB gains (species CE / family CE; family wins):
- Primary tau .25 .213296/.269966, 11/12; 1 .219632/.252936, 11/12; 4 .214379/.224532, 11/12.
- Rmax tau1 .222499/.254451, 11/12; insect-positive 43 taxa .243271/.250127, 11/12; edge0 46 taxa .127747/.138253, 8/10. Across these settings and fixed tau values both mean gains positive. Edge0 balanced accuracy .500000 -> .486842, so do not equate CE improvement with reliable binary classification.
- Coarse PS vs PB tau .25 .110252/.156368, 10/10; 1 .110835/.152783, 10/10; 4 .112633/.143394, 10/10.
- Primary genus-held PLS-PB .084533/.159829, 10/12 family means; coarse genus-held PS-PB .068358/.116935, 9/10.
- Primary 20 separate trees, tau1 PLS-PB species gain .212111–.225666; family gain .247754–.259040; 20/20 positive both.
- Coarse PS-PB species gain .109112–.111890; family gain .151034–.154620; 20/20 positive both.
- Conditional residual integration, tau1: primary PB .655276 -> PLS .456681; coarse PB .644310 -> PS .544086. Same direction. All fixed scenarios and predictions archived. Comparison with prevalence and phylogeny-only on mean-tree primary tau1 passes; no claim of every possible variance setting or inferential significance.
- Descriptive full-fit MAP coefficient L=-.564243, S=+.585975 (standardized predictors) primary PLS; coarse PS S=+.650470. These coefficients are conditional fitted associations without calibrated uncertainty; do not infer biomechanical direction from a ratio alone.

## Decision
DATED_PHYLOGENY_AWARE_BROAD_LABEL_INCREMENT_SUPPORTED / WITHIN_LINEAGE_GENERALITY_UNRESOLVED / VERTICAL_TRANSFER_NOT_ESTABLISHED. Relative digit ratios contain incremental label-prediction information conditional on fixed phylogenetic covariance and body/wing/acoustic proxies, with robust held-family mean gain in this dataset. This strengthens the broad functional-space classification result, not an independent causal mechanism. Species overlap and same original study, unequal label prevalence by family, one missing name, limited mixed-family comparisons, fixed prior scales and taxonomy/label uncertainty remain. Do not describe this as a full inferential phylogenetic correction proving independent adaptation. Prior GV1/2/3/FC1 no-transfer findings and current vertical FD conditional-null decision remain unchanged. No new continuous height, true occupancy, 3D space or macro SDM promotion. Integrate this as the functional constraint tier of the manuscript; keep local vertical use as a separate endpoint and avoid further same-support tuning.

## Execution readback
```
CT_PHYLO_SUPPORT {"matched": 61, "unmatched": ["mormoops_blainvillii"], "families": 12, "open": 14, "clutter": 47, "coarse": 33, "coarse_families": 10, "coarse_open": 11, "coarse_clutter": 22}
CT_PHYLO_AUDIT {"status": "COMPLETE_EXPLORATORY", "support": {"matched": 61, "unmatched": ["mormoops_blainvillii"], "families": 12, "open": 14, "clutter": 47, "coarse": 33, "coarse_families": 10, "coarse_open": 11, "coarse_clutter": 22}, "fits": 5458, "max_gradient": 9.980712090129629e-11, "max_replay_error": 6.661338147750939e-16, "max_prediction_variance": 3.9746658919089772}
MEAN FAMILY PRIMARY
tree setting  split  tau integration model  n  families  open  clutter  species_CE  family_CE    brier  balanced_accuracy  mixed_family_auc  mixed_families
mean    Rmax family  1.0      plugin     B 61        12    14       47    0.647098   0.769550 0.219246           0.489362          0.318519               3
mean    Rmax family  1.0      plugin     L 61        12    14       47    0.533870   0.703950 0.180365           0.489362          0.548148               3
mean    Rmax family  1.0      plugin    LS 61        12    14       47    0.436020   0.486763 0.137299           0.621581          0.503704               3
mean    Rmax family  1.0      plugin     N 61        12    14       47    0.597109   0.719120 0.198045           0.500000          0.500000               3
mean    Rmax family  1.0      plugin     P 61        12    14       47    0.597078   0.690983 0.201967           0.500000          0.500000               3
mean    Rmax family  1.0      plugin    PB 61        12    14       47    0.660012   0.718764 0.230637           0.468085          0.385185               3
mean    Rmax family  1.0      plugin    PL 61        12    14       47    0.520773   0.629717 0.172395           0.500000          0.577778               3
mean    Rmax family  1.0      plugin   PLS 61        12    14       47    0.437513   0.464313 0.137504           0.621581          0.503704               3
mean    Rmax family  1.0      plugin    PS 61        12    14       47    0.556213   0.534041 0.188617           0.518237          0.329630               3
mean    Rmax family  1.0      plugin     S 61        12    14       47    0.537147   0.537147 0.177638           0.539514          0.307407               3
mean    Rmax family  1.0      plugin     U 61        12    14       47    0.693147   0.693147 0.250000           0.500000          0.500000               3
mean  coarse family  1.0      plugin     B 33        10    11       22    0.628903   0.629583 0.218130           0.590909          0.562500               2
mean  coarse family  1.0      plugin     L 33        10    11       22    0.656510   0.680596 0.230463           0.613636          0.675000               2
mean  coarse family  1.0      plugin    LS 33        10    11       22    0.528583   0.503441 0.179160           0.704545          0.587500               2
mean  coarse family  1.0      plugin     N 33        10    11       22    0.708832   0.783033 0.254890           0.500000          0.500000               2
mean  coarse family  1.0      plugin     P 33        10    11       22    0.726606   0.763000 0.265675           0.363636          0.500000               2
mean  coarse family  1.0      plugin    PB 33        10    11       22    0.649984   0.647938 0.228352           0.477273          0.562500               2
mean  coarse family  1.0      plugin    PL 33        10    11       22    0.646249   0.664497 0.227014           0.590909          0.700000               2
mean  coarse family  1.0      plugin   PLS 33        10    11       22    0.526492   0.501690 0.178474           0.704545          0.650000               2
mean  coarse family  1.0      plugin    PS 33        10    11       22    0.539149   0.495155 0.181489           0.681818          0.487500               2
mean  coarse family  1.0      plugin     S 33        10    11       22    0.518635   0.471754 0.171210           0.727273          0.400000               2
mean  coarse family  1.0      plugin     U 33        10    11       22    0.693147   0.693147 0.250000           0.500000          0.500000               2
mean   edge0 family  1.0      plugin     B 46        10     8       38    0.538469   0.533799 0.165021           0.500000          0.402778               3
mean   edge0 family  1.0      plugin     L 46        10     8       38    0.459993   0.484424 0.146703           0.500000          0.722222               3
mean   edge0 family  1.0      plugin    LS 46        10     8       38    0.414983   0.386204 0.130903           0.473684          0.527778               3
mean   edge0 family  1.0      plugin     N 46        10     8       38    0.543360   0.530136 0.166412           0.500000          0.500000               3
mean   edge0 family  1.0      plugin     P 46        10     8       38    0.525345   0.515017 0.161593           0.500000          0.500000               3
mean   edge0 family  1.0      plugin    PB 46        10     8       38    0.541185   0.524155 0.168182           0.500000          0.402778               3
mean   edge0 family  1.0      plugin    PL 46        10     8       38    0.449583   0.460981 0.141927           0.500000          0.736111               3
mean   edge0 family  1.0      plugin   PLS 46        10     8       38    0.413438   0.385902 0.130452           0.486842          0.541667               3
mean   edge0 family  1.0      plugin    PS 46        10     8       38    0.484351   0.430594 0.153912           0.500000          0.444444               3
mean   edge0 family  1.0      plugin     S 46        10     8       38    0.476701   0.424495 0.149892           0.500000          0.444444               3
mean   edge0 family  1.0      plugin     U 46        10     8       38    0.693147   0.693147 0.250000           0.500000          0.500000               3
mean  insect family  1.0      plugin     B 43        12    13       30    0.728379   0.729450 0.259627           0.466667          0.341751               3
mean  insect family  1.0      plugin     L 43        12    13       30    0.678321   0.726546 0.242099           0.450000          0.562290               3
mean  insect family  1.0      plugin    LS 43        12    13       30    0.481900   0.456127 0.158240           0.625641          0.580808               3
mean  insect family  1.0      plugin     N 43        12    13       30    0.679720   0.692480 0.239338           0.500000          0.500000               3
mean  insect family  1.0      plugin     P 43        12    13       30    0.694362   0.697777 0.247851           0.500000          0.500000               3
mean  insect family  1.0      plugin    PB 43        12    13       30    0.723802   0.698796 0.260408           0.416667          0.638047               3
mean  insect family  1.0      plugin    PL 43        12    13       30    0.645762   0.657989 0.228988           0.450000          0.617845               3
mean  insect family  1.0      plugin   PLS 43        12    13       30    0.480531   0.448669 0.157979           0.625641          0.648148               3
mean  insect family  1.0      plugin    PS 43        12    13       30    0.526324   0.465208 0.175505           0.658974          0.452862               3
mean  insect family  1.0      plugin     S 43        12    13       30    0.507646   0.445974 0.165980           0.658974          0.434343               3
mean  insect family  1.0      plugin     U 43        12    13       30    0.693147   0.693147 0.250000           0.500000          0.500000               3
mean primary family  1.0      plugin     B 61        12    14       47    0.648726   0.769770 0.219987           0.468085          0.318519               3
mean primary family  1.0      plugin     L 61        12    14       47    0.535821   0.702368 0.181094           0.478723          0.566667               3
mean primary family  1.0      plugin    LS 61        12    14       47    0.439413   0.486856 0.138467           0.621581          0.503704               3
mean primary family  1.0      plugin     N 61        12    14       47    0.597109   0.719120 0.198045           0.500000          0.500000               3
mean primary family  1.0      plugin     P 61        12    14       47    0.597078   0.690983 0.201967           0.500000          0.500000               3
mean primary family  1.0      plugin    PB 61        12    14       47    0.659875   0.717743 0.230579           0.468085          0.385185               3
mean primary family  1.0      plugin    PL 61        12    14       47    0.520872   0.627418 0.172415           0.500000          0.596296               3
mean primary family  1.0      plugin   PLS 61        12    14       47    0.440243   0.464807 0.138588           0.621581          0.503704               3
mean primary family  1.0      plugin    PS 61        12    14       47    0.555672   0.533105 0.188447           0.518237          0.329630               3
mean primary family  1.0      plugin     S 61        12    14       47    0.537998   0.536949 0.178112           0.539514          0.296296               3
mean primary family  1.0      plugin     U 61        12    14       47    0.693147   0.693147 0.250000           0.500000          0.500000               3
MEAN COMPARISONS
tree setting  split  tau new old  n  families  species_gain  family_gain  family_wins
mean    Rmax family 0.25 PLS  PB 61        12      0.215744     0.270799           11
mean    Rmax family 0.25  PS  PB 61        12      0.106744     0.212622           11
mean    Rmax family 1.00 PLS  PB 61        12      0.222499     0.254451           11
mean    Rmax family 1.00  PS  PB 61        12      0.103799     0.184724           11
mean    Rmax family 4.00 PLS  PB 61        12      0.216174     0.225492           11
mean    Rmax family 4.00  PS  PB 61        12      0.098418     0.148414           11
mean    Rmax  genus 1.00 PLS  PB 61        12      0.087771     0.160987           10
mean    Rmax  genus 1.00  PS  PB 61        12      0.052613     0.140306           10
mean  coarse family 0.25 PLS  PB 33        10      0.107608     0.133054            8
mean  coarse family 0.25  PS  PB 33        10      0.110252     0.156368           10
mean  coarse family 1.00 PLS  PB 33        10      0.123492     0.146248            9
mean  coarse family 1.00  PS  PB 33        10      0.110835     0.152783           10
mean  coarse family 4.00 PLS  PB 33        10      0.152857     0.163931            9
mean  coarse family 4.00  PS  PB 33        10      0.112633     0.143394           10
mean  coarse  genus 1.00 PLS  PB 33        10      0.068700     0.101099            9
mean  coarse  genus 1.00  PS  PB 33        10      0.068358     0.116935            9
mean   edge0 family 0.25 PLS  PB 46        10      0.126498     0.145688            8
mean   edge0 family 0.25  PS  PB 46        10      0.061388     0.105676            7
mean   edge0 family 1.00 PLS  PB 46        10      0.127747     0.138253            8
mean   edge0 family 1.00  PS  PB 46        10      0.056834     0.093561            7
mean   edge0 family 4.00 PLS  PB 46        10      0.114351     0.118854            8
mean   edge0 family 4.00  PS  PB 46        10      0.043127     0.067537            7
mean   edge0  genus 1.00 PLS  PB 46        10      0.073726     0.094136            8
mean   edge0  genus 1.00  PS  PB 46        10      0.053256     0.092491            8
mean  insect family 0.25 PLS  PB 43        12      0.245115     0.265076           11
mean  insect family 0.25  PS  PB 43        12      0.212500     0.265393           12
mean  insect family 1.00 PLS  PB 43        12      0.243271     0.250127           11
mean  insect family 1.00  PS  PB 43        12      0.197479     0.233588           12
mean  insect family 4.00 PLS  PB 43        12      0.239728     0.226482           11
mean  insect family 4.00  PS  PB 43        12      0.173847     0.187639           12
mean  insect  genus 1.00 PLS  PB 43        12      0.113023     0.163448           10
mean  insect  genus 1.00  PS  PB 43        12      0.106511     0.171940           11
mean primary family 0.25 PLS  PB 61        12      0.213296     0.269966           11
mean primary family 0.25  PS  PB 61        12      0.107433     0.212825           11
mean primary family 1.00 PLS  PB 61        12      0.219632     0.252936           11
mean primary family 1.00  PS  PB 61        12      0.104203     0.184638           11
mean primary family 4.00 PLS  PB 61        12      0.214379     0.224532           11
mean primary family 4.00  PS  PB 61        12      0.098387     0.148126           11
mean primary  genus 1.00 PLS  PB 61        12      0.084533     0.159829           10
mean primary  genus 1.00  PS  PB 61        12      0.052589     0.140120           10
CONDITIONAL SENSITIVITY
tree setting  split  tau integration model  n  families  open  clutter  species_CE  family_CE    brier  balanced_accuracy  mixed_family_auc  mixed_families
mean    Rmax family  1.0 conditional     P 61        12    14       47    0.601037   0.678784 0.204351           0.500000          0.500000               3
mean    Rmax family  1.0 conditional    PB 61        12    14       47    0.655431   0.702834 0.229749           0.468085          0.385185               3
mean    Rmax family  1.0 conditional   PLS 61        12    14       47    0.454338   0.476193 0.142784           0.621581          0.503704               3
mean    Rmax family  1.0 conditional    PS 61        12    14       47    0.559726   0.537946 0.189513           0.518237          0.329630               3
mean  coarse family  1.0 conditional     P 33        10    11       22    0.717778   0.747659 0.261746           0.363636          0.500000               2
mean  coarse family  1.0 conditional    PB 33        10    11       22    0.644310   0.643510 0.226485           0.477273          0.562500               2
mean  coarse family  1.0 conditional   PLS 33        10    11       22    0.528308   0.508157 0.178118           0.704545          0.650000               2
mean  coarse family  1.0 conditional    PS 33        10    11       22    0.544086   0.505673 0.183258           0.681818          0.487500               2
mean   edge0 family  1.0 conditional     P 46        10     8       38    0.530623   0.517287 0.166359           0.500000          0.500000               3
mean   edge0 family  1.0 conditional    PB 46        10     8       38    0.545552   0.526035 0.172963           0.500000          0.402778               3
mean   edge0 family  1.0 conditional   PLS 46        10     8       38    0.420783   0.394748 0.131444           0.486842          0.541667               3
mean   edge0 family  1.0 conditional    PS 46        10     8       38    0.487574   0.433846 0.155737           0.500000          0.444444               3
mean  insect family  1.0 conditional     P 43        12    13       30    0.686529   0.688981 0.245171           0.500000          0.500000               3
mean  insect family  1.0 conditional    PB 43        12    13       30    0.711471   0.689946 0.256295           0.416667          0.638047               3
mean  insect family  1.0 conditional   PLS 43        12    13       30    0.490722   0.463514 0.160386           0.625641          0.648148               3
mean  insect family  1.0 conditional    PS 43        12    13       30    0.534318   0.482307 0.178226           0.658974          0.452862               3
mean primary family  1.0 conditional     P 61        12    14       47    0.601037   0.678784 0.204351           0.500000          0.500000               3
mean primary family  1.0 conditional    PB 61        12    14       47    0.655276   0.701962 0.229678           0.468085          0.385185               3
mean primary family  1.0 conditional   PLS 61        12    14       47    0.456681   0.477116 0.143765           0.621581          0.503704               3
mean primary family  1.0 conditional    PS 61        12    14       47    0.559219   0.537149 0.189332           0.518237          0.329630               3
TREE COMPARISONS
             trees  species_gain_min  species_gain_max  family_gain_min  family_gain_max  positive_species  positive_family
setting new                                                                                                                
coarse  PLS     20          0.121613          0.124953         0.143280         0.147553                20               20
        PS      20          0.109112          0.111890         0.151034         0.154620                20               20
primary PLS     20          0.212111          0.225666         0.247754         0.259040                20               20
        PS      20          0.099431          0.109001         0.180383         0.190091                20               20
FULL MAP COEFFICIENTS
tree setting model term  estimate
mean primary   PLS    L -0.564243
mean primary   PLS    S  0.585975
mean primary    PS    S  0.618421
mean  insect   PLS    L -0.505818
mean  insect   PLS    S  0.775027
mean  insect    PS    S  0.813999
mean   edge0   PLS    L -0.500835
mean   edge0   PLS    S  0.568736
mean   edge0    PS    S  0.634066
mean    Rmax   PLS Lmax -0.570751
mean    Rmax   PLS    S  0.589083
mean    Rmax    PS    S  0.618478
mean  coarse   PLS    L -0.509940
mean  coarse   PLS    S  0.688746
mean  coarse    PS    S  0.650470
```

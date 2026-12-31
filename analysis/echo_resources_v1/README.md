# Forest access and fruit-resource height in repeated fruit-bat pairs

The previous analysis supplied 107 narrowing pairs and 256 comparisons across guilds. Of these, 76 pairs and 207 comparisons involved fruit bats. Models use all 396 order-preserving fruit comparisons (99 pairs), including widening, to avoid selecting on the outcome. Both species were observed by capture in both forests. Same-pair differencing keeps species identity and fixed interspecific differences constant. Observations overlap across species, forests and partners.

## Findings

* At 15 km, 94 pairs contribute 327 comparisons across 15 forests. Per SD of openness, the adjusted change in the lower member's upper share was +22.75 percentage points and compression was +13.93 points. Their conditional forest residual shuffles gave nominal P=.040 and .038. The two environmental contrasts jointly did not outperform random reassignment of entire forest profiles for compression (P=.503). The lower response fell to −0.76 points after omitting Paracou. Compression remained positive after every forest omission but changed sign with equal forest-pair weighting. These are different target populations.
* At 5 km, higher potential fruit share was associated with wider separation (compression −15.68 points, conditional P=.018). This result was sensitive to canopy threshold. On the same 12 forests and 116 comparisons the 15 km coefficient was −5.4 points, P=.347. A sign difference across unmatched panels cannot establish a scale effect.
* Local historical stem counts cover six forests, 35 pairs and 71 comparisons. Resource and openness coefficients for compression were −1.89 and +8.64 points, respectively. Neither was individually well resolved. The plant data do not establish fruit crop quantity at capture time.
* The same-survey diets in local.csv yield 12 distinct species-by-forest-pair contrasts (6 species, 4 forests). Eight signs agree, with repeated species and some very small changes. No independent estimate of ripe-fruit density follows. Neither sensory-motor access nor fruit tracking is identified as the general driver.

## Reproduction

Run python analyze.py, python sensitivity.py, python mechanism.py and python verify.py in order, here with numpy, pandas and scipy. Parent commit 124127f4 provides echo_asymmetry_v1, echo_plasticity_v1 and gleaner_traits_v1 inputs. Four files were imported unchanged from commit a6e191b44c968157c43f669aeed5ebb6b294f17e in the same repository.

| Here | Original path beneath analysis |
| --- | --- |
| diet.csv | forest31_stage_v12/profiles.csv |
| inventory.csv | forest31_inventory_v2/outputs/profiles.csv |
| resource_potential_profiles.csv.gz | forest31_plant_potential_v1/outputs/resource_potential_profiles.csv.gz |
| local_diet_ledger.csv.gz | forest31_resource_shift_v1/outputs/local_diet_ledger.csv.gz |

Openness is GEDI mean longest low-PAVD run across the two height windows in the previous analysis. GIFT and Tallo describe dietary plant stature across diet studies. Local diet values average distinct foods with known reference log genus stature in the same survey. Forest resource potential uses fleshy-fruit plant species and assumed fruit height factors (0.6, 0.8 or 1.0 of plant height). Default is 0.8 and 10 m, with half canopy as a sensitivity. reg5 and reg15 are annual presence unions, count and presence use eligible named historical inventories. All are proxies. Coverage.csv (lowercase filename) counts eligible comparisons separately, and links.csv retains missing values. A and B are forest IDs in database order. lower_up and upper_down use the more open versus less open orientation. Positive compression means narrowing.

Effects.csv (lowercase filename) uses signed A to B differences and no intercept, with equal total weight per pair and forest-standardized predictors. The P values are approximate conditional tests shuffling the forest residual of one predictor after linear adjustment for the other. They assume residual exchangeability and are exploratory with no multiplicity correction. The diet modifier tests are secondary. Joint.csv (lowercase filename) permutes both predictors together for a joint uncentered R² test. Other weights give equal totals to each forest pair or lower species. External ranks use surveys outside the two focal forests. Mechanism.csv (lowercase filename) uses forest and species fixed effects plus assumed phylogenetic and independent species slopes on both environmental predictors. It tests standardized stature, short pulse, log III/V, mass and the sensory × wing product interacting with both gradients. P values are conditional and nominal. Sparse fits, especially 5 km with eight GIFT-linked species, can yield coefficients outside the probability range. No coefficient is a causal estimate.

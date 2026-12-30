# Wing digits, sonar and vertical habitat use

![Partial associations](digits.svg)

For the 34 species with 150 species by forest records across 19 capture forests, the log ratio of total digit III to total digit V predicts greater upper use after adjusting for log mass, forearm and low call frequency (median standardized slope 0.508, P=.0012). In a model separating the two log lengths, the partial slope is negative for digit V (P=.000078) and positive for III (P=.052). The lengths correlate at .94. These coefficients are conditional associations, not measurements of independent bone function. The same negative V direction holds when leaving out any forest, genus or species. In the 21 audited complete-total records alone, P=.055 for V adjusted only for mass, forearm and frequency. A broader model additionally including III, aspect ratio and wing loading gives P=.039 for V in those 21 species. No direct flight tests or measurements of individual phalanges.

Use Python, numpy, scipy, pandas and matplotlib in this directory. Run with OPENBLAS_NUM_THREADS=1 in this order.

```
python digits.py
python robustness.py
python extra.py
python resource.py
python plot.py
```

Input subsets bones.csv and capture.csv come from trait_niche_evolution_v1/inputs.sh via prep.py. Preserve sibling environmental_ou_v1, sonar_climate_v1, eco_sonar_v1, large_prey_sonar_v1 and prey_sonar_v1. Species-level upper use averages forest-centered upper shares. Acoustic within-forest data and above-canopy ranks use other species and methods. Only four species overlap between capture and above-canopy panels. The latter averages region-centered fractional ranks. See trait_niche_evolution_v1 for construction. Plant height is food plant stature. Raw digit ratios are recalculated from paired lengths. Previously compiled finger ratios can differ. The correlated digit measurements can give standardized slopes above one.

Effects are medians across 20 trees, Pagel lambda profiled by ML in 0.05 steps. Approximate t tests are conditional on fitted lambda. q adjusts the median nominal P values separately for the ratio, joint, sonar and synergy families across 11 responses. Additional models, subgroup comparisons and deletion tests are exploratory. Lowplant denotes at most 10 percent plant diet, including other non-insect diets. Unavailable outcomes are omitted. Dropping a species or genus retains original forest centering. Sampling precision and site dependence are not modeled in these species means.

Resource tests use the same insect-dominated species pool for all four traits within a panel. Remove mass and forearm effects from each log trait, then average over range members per cell, minimum three. Predictors are negative log catch, negative tree cover within 3 km and their standardized interaction. Lifeplan models include realm, rainfall and absolute latitude. Test two-sided deviations from the mean of 4,999 within-genus trait permutations. The UK definition uses forewing length at least 20 mm in summer, as in large_prey_sonar_v1. The Montana sample panel has only one species with both lengths and cannot support a matched dietary selection analysis.

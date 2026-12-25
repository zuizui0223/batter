# Rank-preserving seven-layer allocation across capture and acoustic surveys

25 December 2026 · [Parent analysis](../README.md) · [Orders](orders.csv) · [Spacing](gaps.csv) · [Matched forecasts](matched.csv) · [Capture uncertainty](reference.csv) · [Seven-layer allocations](cube.csv)

![Held forest results](rank7.png)

A uses only dyads with both traits for both species. B and C include all eligible capture dyads with observed order retained. Fixed spacing predicts zero shift and receives half credit by convention. Dotted lines mark that baseline. The methods cover different sets of species and landscapes.

## Findings

Across 30 landscapes the input contains 144 species, 13,790 captures and 164,802 acoustic records plus proportion-only Limousin. Single-landscape holdouts with all methods withheld together gave 68.5% capture and 64.5% acoustic order accuracy across all non-tied observations. In the complete two-trait subset, scores rose to 77.6% (18 capture forests, 294 distinct dyads, 591 comparisons) and 90.4% (6 acoustic forests, 21 dyads, 37 comparisons). These subsets change composition. History alone achieved 76.0% and 92.0% on the same complete subsets. Neither the high acoustic score nor the difference between methods demonstrates a trait effect.

GEDI profiles cover 10 forests and 18,453 shots. On simultaneous two-forest holdouts, capture order was retained in 76.1% of non-tied comparisons after weighting. The model enforces a common order and cannot recover reversals. It got both orders correct in 70.3% overall and 91.4% conditional on observed persistence.

| Capture model | Direction % | MAE in upper-share points | Mean predicted absolute shift in points |
|---|---:|---:|---:|
| Fixed spacing | 50.0* | 23.2 | 0 |
| Upper density multiplier | 39.3 | 23.8 | 1.6 |
| Gap multiplier | 46.7 | 24.0 | 2.4 |
| Profile only | 51.7 | 23.4 | 2.4 |
| Profile + upper multiplier | 47.3 | 24.1 | 3.0 |

*Half-credit convention. All rows use the same 45 forest pairs, 383 distinct dyads and 1,146 panel comparisons with observed order retained. Mean observed absolute shift was 23.2 points. Only 15/45 forest pairs had lower error than fixed spacing in the joint model. With complete traits only, joint direction accuracy was 40.4% across 100 dyads and 323 comparisons, with MAE 27.1 versus 25.3 points. With at least ten observations per species in both panels, direction accuracy was 46.3%. Equal dyad weights gave 50.9% on the full stable set. Restricting Madre Selva to its pooled panel gave 47.3%. Capture-only training gave 52.4% but MAE 24.5 points. Acoustic transfer is limited to one GEDI pair (Amana and BDFFP), 2/14 stable comparisons correct.

On the previous 205 stable comparisons, both ranks were correct in 94.6% versus 91.6% before, direction in 41.0% versus 42.9%, and MAE was 29.7 versus 33.6 points (fixed spacing 27.8). Training coverage, model and estimation changed together. This comparison cannot isolate a causal effect of the constraint. For Artibeus lituratus and Carollia perspicillata the new model got both ranks correct throughout but only 35.6% of directions in the expanded panel set.

A separate observation-only reference drew 3,000 sets of latent shares using uniform priors, effort ratios and beta-binomial likelihoods, reusing each sampled record wherever it appeared. At rho 0.02 the joint model achieved mean directional agreement 47.6% (central 95% of draws 41.8–53.1%). Its MAE beat fixed spacing in 2.9% of draws. These are conditional on the observed stable set and fitted predictions. They do not capture uncertainty from resampling landscapes or model selection.

## Design

1. Use the parent surveys and species tables at e783ab17. Exclude Greensboro. Count all HDC records in the inventory and primary fit, with a separate noHDC acoustic exclusion following the parent acoustic filter. Keep the parent Madre Selva panels together throughout holdout. The pooled-only sensitivity addresses possible overlap. The same forest never supplies training records of either method when held out.
2. Model species rank as standardized log D3/D5 and negative log search bandwidth with method-specific slope deviations plus a shared species random intercept. Missing standardized traits contribute zero using training-species moments. New species and held panels have zero fitted offsets. The sign of each coefficient is learned. Only within-method rank preservation is imposed.
3. Multiply rank by exp(gamma × standardized 30–35 m PAVD), with gamma bounded at ±0.9. Add method and panel intercepts. Multiply the resulting tilt by centered scaled layer height and add a common coefficient times within-profile centered PAVD divided by 0.1. Softmax gives seven 5 m shares covering 0–35 m. The positive multiplier and common profile imply monotone upper shares. Missing GEDI supplies a neutral multiplier and no profile term. Only matched forests enter the double holdouts. The gap model replaces d30 by gap7.
4. Compare mean per-layer mass above and below 10 m, applying log effort ratio as offset. The assumed observation split follows the previous analysis. Use beta-binomial overdispersion 0.02 (also 0.10), with unit-weight fractional cross entropy for Limousin. Gaussian penalties give joint posterior modes with fixed prior SDs, including 1.25 for species and 0.9 for panels. No separately estimated detection probabilities, phylogenetic adjustment or absolute flight heights are identified by this fit. Acoustic events can be correlated. No inference of competition or absence of real spacing changes follows.
5. Average dyads within panels, panels within landscapes and landscapes equally, using analogous panel pairs and forest pairs for spacing. The gap is the absolute difference in effort-adjusted upper shares. Score its signed second-minus-first change. Omit observed ties for order and zero observed shifts for direction. Score prediction ties at 0.5. The all scope in gaps.csv includes reversals. Folds overlap.

## Files and replay

The three frozen files [profiles.csv](profiles.csv), [horizontal.csv](horizontal.csv) and [h7_pairs.csv](h7_pairs.csv) come from [the earlier model](https://github.com/zuizui0223/batter/tree/60b8c24a2c928d9fe752113f777f54268a79a145/two_trait_sdm/seven/axes/contrast/phylo/structure/matched7). The cube contains 250 held survey rows in matched forests. For 100 rows with historical horizontal score H, seven scores sum to H. These conditional scores do not validate geographic occurrence or individual layers. Unmeasured layers remain model-based.

Run here with NumPy, pandas, SciPy and Matplotlib.

~~~sh
export OPENBLAS_NUM_THREADS=1
python rank7.py
python score.py
python verify.py
python plot.py
gzip -knf fits.csv paired.csv edges.csv
~~~

[Fold coefficients](fits.csv.gz) · [Joint dyads](paired.csv.gz) · [Forest-pair summaries](edges.csv.gz). Temporary single and double holdout caches are regenerated. Verification checks the gradient, perturbation of both held methods, normalization, order preservation in scoring and matching of every previous stable observation. Numerical results are exploratory.

# Seven-layer SDM with digit ratio, acoustic PC1 and upper-canopy density

24 December 2026 · Exploratory transfer analysis · [Previous acoustic contrasts](ACOUSTIC.md) · [Original seven-layer model](../../../../../README.md)

![Held-out vertical order and spacing](pc7.png)

[Full grid](pc7_atlas.npz) · [Out-of-fold forest scores](pc7_cube.csv) · [Validation](pc7_tests.csv) · [Dyads](pc7_dyads.csv) · [Alternative weights](pc7_weights.csv)

## Manuscript results

We assessed vertical allocation across 77 species-panel records from 23 taxa in ten landscapes. In single-landscape holdouts, the integrated model recovered 78.1% of non-tied species orderings, compared with 77.0% for digit ratio alone and 77.2% for the model without a species-specific response to structure. In simultaneous two-landscape holdouts, observed ordering persisted in 88.2% of comparisons averaged equally across 45 landscape pairs. The model predicted persistence in 96.3% and got the ordering correct in both forests in 84.0%. It detected only 17.1% of reversals under this weighting. A fixed two-trait model already got both orders right in 83.8%.

For species retaining order, the direction of expansion or contraction was recovered in 61.3% of comparisons. The mean absolute predicted shift in spacing was 0.029 versus 0.278 observed in units of effort-adjusted upper capture share. The ratio of means was 10.5%. Prediction reduced mean absolute error from 0.2781 under constant spacing to 0.2742 (1.4%, 27 of 45 landscape pairs). The improvement persisted weakly under single-landscape scoring exclusions (0.0005–0.0069). Rank transfer is largely attributable to the existing morphology baseline. The model overpredicts conservation and strongly attenuates spacing changes.

## Dependence on support

- The 284 panel-pair comparisons include 82 distinct dyads, 205 stable comparisons, 61 reversals and 18 ties. The raw stable fraction among non-ties is 77.1%. Equal dyad weighting gives 69.6% observed stability, 95.2% predicted stability, 58.6% correct in both forests and 49.1% correct spacing direction. Removing Artibeus lituratus paired with Carollia perspicillata leaves 28 evaluable forest pairs and 65.8% direction accuracy. That exclusion applies only to cross-forest scoring. Folds and species pairs are dependent.
- Approximate source-specific windows reduce direction accuracy to 43.9% and give MAE 0.2822. With a ten-capture cutoff, 32 forest pairs yield 62.2% accuracy and MAE 0.267 against 0.270 for zero change. [Weak ridge](pc7_weak.csv) increases predicted magnitude to 0.043, still well below the observed 0.278. The three-window check over nine records from two forests gives mean total variation 0.338 versus 0.327 for equal allocation. Actual seven-bin flight heights are unobserved.
- [Sampling simulations](pc7_sampling.csv) retain each count and effort ratio and reuse species-panel draws within each held pair. In 3,000 simulations per pair, holding latent upper shares constant at the average of the two predictions gave apparent changes of 0.148, 0.169 and 0.217 for binomial sampling and beta-binomial intraclass correlations of 0.02 and 0.10. Using both predictions separately gave 0.150, 0.170 and 0.218. Stable comparisons were reselected in each draw and empty draws omitted within panel pairs. These conditional diagnostics do not provide a null test or a decomposition of observed change into ecological and sampling contributions.

## Model and assessment

At 5 m midpoints from 2.5 to 32.5 m, let z = (height − 17.5)/15. Use standardized log third-to-fifth digit ratio D, acoustic PC1 A from standardized log bandwidth, peak frequency and duration oriented toward longer calls, and upper-canopy density C standardized over training forests and clipped at ±2.5 SD. For forest tests, C is the [trough-standardized](BALANCE.md) mean 30–35 m PAVD. Reference trough frequencies, PCA, species scaling and environmental scaling use training observations only. Local B is the seven-band PAVD profile centered within forest and divided by 0.1. Seven layer shares are the softmax of

~~~text
z (b0 + b1 D + b2 A + b3 C + b4 C A) + b5 B
~~~

The inherited [observation model](../../../../../README.md) compares mean predicted scores per unit height in upper and lower capture windows. The primary split is 10 m. Fractional cross-entropy gives equal weights to forests, panels within forest and species within panel, with ridge 0.1. The model is predictive and does not propagate phylogenetic random slopes from the association analyses. Variables were chosen following earlier tests on these data. This is retrospective blocked validation, with species allowed to recur in training.

For one held forest, rank is the proportion of correctly ordered species pairs. For two held forests, let g be the absolute difference between the two species' upper shares. Score the signed shift g2 − g1 in comparisons retaining observed order. The error is absolute deviation from this shift. Direction omits zero observed shifts and credits a predicted tie with 0.5. The sign convention for forest order is alphabetical. Average within panel pair, then forest pair, then across defined forest pairs. This differs from earlier analyses of changes in signed species differences including reversals. The [influence table](pc7_influence.csv) omits landscape pairs from scoring without changing the remaining fits.

## Horizontal support and map

[Horizontal scores](horizontal.csv) come from the [pinned legacy field](https://github.com/zuizui0223/batter/blob/456f2f754ad0b667d614c20fd45ed0918462c734/prospective/heldforest_horizontal_wing_fd/forest_H.csv). The horizontal fit was held fixed. We tested allocation conditional on species and landscape, without validating geographic occurrence or composition independently. The forest cube has 230 species-landscape allocations, 80 with a horizontal multiplier. Missing scores remain blank. For positive H, multiplying every layer by H cancels from within-species upper share. Of the observed records, 36 have horizontal support in eight landscapes. There, rank accuracy is 85.7%, direction accuracy 49.3% over 28 pairs and shift MAE 0.276 versus 0.273 for no change. In a [conditional product check](pc7_product.csv), total variation of H-weighted two-window allocations is 0.261 versus 0.304 for equal shares, using identical H on both sides.

The [atlas](pc7_atlas.npz) uses the grid-specific full fit with raw 30–35 m grid PAVD and seven local grid layers. Individual footprint standardization is unavailable at every map cell. The corresponding grid holdouts yield rank 78.4%, observed versus predicted stability 88.2% versus 95.6%, direction 56.5% and error 0.271. Among 17,007 locations, 3,276 lie outside the training density range. The 18-taxon grid contains 257,173 supported species-cells. All seven scores sum to the original horizontal score within numerical tolerance. NaN denotes missing support. Scores are relative scenarios. Grid cells and landscapes are not independent validation replicates.

~~~python
import numpy as np
a = np.load('pc7_atlas.npz')
print(a['score'].shape, a['bounds_m'], a['outside_density'].sum())
k = a['species'].tolist().index('carollia_perspicillata')
profile = a['score'][:, k, :]
~~~

## Reproduction

Run in this directory with Python, pandas, NumPy, SciPy and Matplotlib. Use the committed source arrays cube.npz and pavd.npz in their original parent directories. An optional local copy of each array and triples.csv takes precedence. No new external data are needed.

~~~sh
export OPENBLAS_NUM_THREADS=1
python seven_pc.py
python pc7_map.py
python pc7_diagnostics.py
python pc7_product.py
python pc7_plot.py
~~~

[Single-forest results](pc7_forest.csv) · [Held allocations](pc7_held.csv) · [Forest pairs](pc7_links.csv) · [Three-window predictions](pc7_three.csv) · [Full grid parameters](pc7_grid.json)

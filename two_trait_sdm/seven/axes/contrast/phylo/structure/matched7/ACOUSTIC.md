# Which call traits account for upper-canopy responses?

24 December 2026 · Exploratory extension of [the balanced footprint analysis](BALANCE.md)

![Acoustic interaction estimates and transfer errors](acoustic.png)

## Manuscript results

In separate models across ten landscapes, species with narrower search-call bandwidth, lower peak frequency or longer duration showed a greater relative shift toward upper captures as plant area volume density at 30–35 m increased. The standardized interactions were −0.904, −0.555 and +0.838, respectively. Among 16 recurring species, absolute correlations between log call traits ranged from 0.732 to 0.823. Joint estimates were imprecise, and duration changed sign. Allowing the three density interactions to depart from the direction specified by acoustic PC1 yielded little evidence of additional explanatory power (two-degree-of-freedom parametric bootstrap P = 0.591). A three-degree-of-freedom test of all density-by-call interactions in the full model gave P = 0.120. We retain PC1 as a descriptive summary. The data do not isolate an independent sensory mechanism.

| Trait | Separate estimate (approximate 95% interval) | Joint estimate (approximate 95% interval) | Separate / joint Holm P |
|---|---:|---:|---:|
| Bandwidth | −0.904 (−1.538, −0.270) | −0.400 (−1.510, 0.710) | 0.021 / 0.886 |
| Peak frequency | −0.555 (−0.991, −0.118) | −0.502 (−1.317, 0.313) | 0.022 / 0.584 |
| Duration | 0.838 (0.044, 1.633) | −0.339 (−1.606, 0.927) | 0.035 / 0.886 |

## Robustness and prediction

- [Correlations](acoustic_corr.csv) include species-level variance inflation factors conditional on the other call traits, digit ratio and mass. These were 5.27, 5.06 and 10.46 in table order. [Single deletions](acoustic_influence.csv) preserved the direction of all separate estimates. Conditional bandwidth changed sign without Amana or Saccopteryx bilineata. Conditional peak frequency remained negative after any one species deletion but reversed without Paracou. Conditional duration reversed without Uroderma bilobatum. [Sensitivity fits](acoustic_models.csv) include the 12 phyllostomid species, within which duration alone was uncertain.
- [Forest permutations](acoustic_perm.csv) gave separate maximum-statistic P values of 0.078, 0.195 and 0.425. The separate associations thus depend on the inferential framework. The previous PC1 coefficient of 0.859 was reproduced. The PC1 direction was estimated on 23 matched species without reference to the response. It accounted for 84.2% of the variance among the three standardized log traits in that pool.
- [Prediction](acoustic_prediction.csv) used the change in signed interspecific differences in effort-adjusted upper capture share. Across 45 overlapping forest pairs, bandwidth gave the lowest single-trait error for density alone (0.314). Peak frequency gave the lowest for density plus trough depth (0.356). Both exceeded the no-change error of 0.295. [Adding each interaction](acoustic_gain.csv) to the other two while retaining all trough interactions changed mean error by +0.0029, −0.0031 and −0.0063 in table order, expressed as error reduction. Only 22, 21 and 19 pairs improved. [Fold scores](acoustic_edges.csv) include separate comparisons omitting the common Artibeus lituratus–Carollia perspicillata pair. All primary folds were estimable.

## Methods

We used the 70 repeated capture records and the two reciprocally balanced descriptors described in [BALANCE.md](BALANCE.md). The estimand is a difference in relative upper capture use among species, conditional on species and sampling panel intercepts. Neither measured flight paths nor seven-bin bat heights were available. Species log traits were standardized over unique recurring species and environments over landscapes. All focal predictors entered as interactions with both density and trough depth, including log digit ratio and log mass. Separate models used one acoustic trait at a time. Joint models allowed all three acoustic traits to interact with both descriptors. The phylogenetic and independent species slope variances were re-estimated by REML with count variance as before. A variance component can reach zero. Approximate intervals use nine degrees of freedom.

[Bootstrap tests](acoustic_boot.csv) used 1,999 null draws per constraint, refitting variance components. Holm correction was applied within each set of three separate or joint coefficient tests. The test beyond PC1 constrained the three density coefficients to lie along the PC1 loading direction expressed in recurring-species SD units, while all three trough interactions stayed free. The omnibus test set all three density-by-call coefficients to zero. The alternative weighted fixed-effects diagnostic permuted whole landscape profiles 9,999 times under exchangeability, adjusting by maximum absolute t within each triplet. This diagnostic omits random slopes. Neither method adjusts for prior selection of the upper-canopy layer.

Prediction used the prior share-scale model and training-only reference weights, standardization and PCA. The control includes wing and mass interactions. The omit models remove only one density interaction from the joint model. Errors are averaged over shared species pairs within panel pairs, then over panel pairs within each forest pair, then equally across forest pairs. Repeated folds are dependent.

Run from this directory using the existing [inputs and dependencies](README.md).

~~~sh
export OPENBLAS_NUM_THREADS=1
python acoustic.py
python acoustic_boot.py
python acoustic_perm.py
python acoustic_predict.py
python acoustic_plot.py
~~~

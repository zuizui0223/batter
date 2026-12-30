# Bat functional traits and ecological niches | analysis release 2

[Read the working manuscript](manuscript.md) · [Trait blocks](Fig1.svg) · [Slopes](Fig2.svg) · [Acoustic sensitivity](Fig3.svg)
## Geographic integration

[Cross-scale figure](Scale.svg) · [Matched contributions](blocks.csv) · [Direct contrasts](contrasts.csv) · [All blocks](joint41.csv) · [Climate profiles](climate.csv)

Release 2 retains the original directory. The frozen world.csv and world.npz are extracted by extract.py from [ecoregional overlays](../eco_sonar_v1/README.md) and [tree data](../environmental_ou_v1/README.md) at 50c1b7011ba9de77be886c237885cf6f65401189. Derived ecoregion values adapted from [Dinerstein et al. 2017 RESOLVE](https://developers.google.com/earth-engine/datasets/catalog/RESOLVE_ECOREGIONS_2017) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [weather and detection scenarios](../sonar_climate_v1/README.md). No additional observations were collected.

* scale.py gives climate as predictor in profile.csv and climate.csv. Negative log frequency increases for lower calls. dry, eco and local increase toward lower precipitation. humidity increases toward lower relative humidity. weather.csv uses the earlier full-range quartiles before removal of unmapped points. Per-tree nominal tests are descriptive.
* For the reverse regression with ecological responses, see sets.csv, blocks.csv, scale_slopes.csv and deletions.csv. global uses 260 species and outside removes all matches to input.csv. forest uses 58 whole-wing species. In these new tables core uses 46 species with digit data and climate overlap. In the original five tables core remains 48 species. q_panel adjusts across axes and blocks within panel only. Sensitivity panels overlap.
* contrasts.csv compares paired acoustic minus morphological contributions in fractions, with 4000 parametric replicates (seed 2314). joint41.csv enters calls, whole wing and digits together on their common support. crossplot.py generates Scale.svg. Figure numbers in the manuscript precede the legacy filenames by one.

## Replay

Use Python 3.12 in this folder. Inputs are frozen, so no downloads or credentials are needed after package installation.

```bash
python -m pip install -r requirements.txt
bash run.sh
sha256sum -c results.sha256
```

run.sh verifies four inputs, rebuilds fourteen CSV tables and four SVG figures and runs numerical identity checks. Exact CSV hashes refer to the development runtime. BLAS or platform differences can change trailing digits. A clean-directory replay with only the scripts, inputs and manifests passed all fourteen hashes. The manuscript is a manually edited snapshot. Recheck values before replacing inputs.

## Analysis sequence

1. input.csv holds repeated named panels. Filter group and method before analysis. Never count all rows as distinct species. phylo.npz contains 20 tree covariances with species labels. freeze.py optionally regenerates the frozen inputs using sibling project directories on the parent revision 66294474198c30b2dc4cadc0ccefdf4c55519f33. See [source preparation](../forest_sensory_motor_v3/README.md) and [bone measurements](../forest_wing_segments_v2/README.md). Source transformations are upstream of this replay.
2. common.py and fit.py build the common-covariance models. global.csv reports mean partial contributions and residual-coordinate permutation tests. axes.csv distinguishes unique (controls-only denominator) and partial (other blocks already included) contributions. The all row compares all six additive terms to the controls. Contributions are conditional and need not sum to the all row. slopes.csv contains standardized signed estimates. Source and biogeographic label combinations enter as indicators. rec describes survey method composition. The main model uses an average normalized tree covariance with fixed lambda 0.5. This is different from taking the median of separate tree fits in release 3.
3. partition.py re-expresses body mass and forearm as two geometric coordinates, tests standardized diet minus upper-use slopes and writes partition.csv. Since mass and forearm are logs, relative mass equals log(mass)/3 minus log(forearm). Allocation equals PH minus MC on the log scale. These are post hoc comparisons. Only the six core cross-response tests are adjusted in this table.
4. special.py recovers the prior uncommitted acoustic analysis in acoustic.csv using the total-length panel. The insect indices come from tools_two_niches_v1 through trait_niche_evolution_v1. Above-canopy scores are region-centred ranks. The 21 and 22 species subsets may overlap, and are not the same as the 48-species panel. See [earlier phylogenetic processing](../trait_niche_evolution_v1/README.md). The original 47.8% result is highly sensitive to diet restrictions.
5. figures.py redraws the figures. check.py tests input identities, table dimensions, four reference acoustic estimates, mean partial contributions and SVG integrity. Random seed 30122026. Input tree averaging is an assumption, not independent replication.

## Interpretation and submission status

The global call and forest digit associations survive selected controls. Paired regional versus vertical contribution contrasts remain uncertain. The interaction test does not establish synergy or compensation. Wing area, loading and bandwidth are not in the six-term comparison. Neither a global causal model nor a validated 3D SDM is fitted. Before submission complete the survey bibliography and record-level permissions, confirm historical name assignments and the component diet definitions, and evaluate an independent dataset with measurements of prey availability and detector performance. No figures or tables should be treated as independent replication of the parent analyses.

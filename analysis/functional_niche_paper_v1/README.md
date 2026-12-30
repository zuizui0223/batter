# Bat functional traits and ecological niches | analysis release 1

[Read the working manuscript](manuscript.md) · [Trait blocks](Fig1.svg) · [Slopes](Fig2.svg) · [Acoustic sensitivity](Fig3.svg)

## Replay

Use Python 3.12 in this folder. Inputs are frozen, so no downloads or credentials are needed after package installation.

```bash
python -m pip install -r requirements.txt
bash run.sh
sha256sum -c results.sha256
```

run.sh verifies both inputs, rebuilds five CSV tables and three SVG figures and runs numerical identity checks. Exact CSV hashes refer to the development runtime. BLAS or platform differences can change trailing digits. A clean-directory replay with only the scripts, inputs and manifests passed all five hashes. The manuscript is a manually edited snapshot. Recheck values before replacing inputs.

## Analysis sequence

1. input.csv holds repeated named panels. Filter group and method before analysis. Never count all rows as distinct species. phylo.npz contains 20 tree covariances with species labels. freeze.py optionally regenerates the frozen inputs using sibling project directories on the parent revision 66294474198c30b2dc4cadc0ccefdf4c55519f33. See [source preparation](../forest_sensory_motor_v3/README.md) and [bone measurements](../forest_wing_segments_v2/README.md). Source transformations are upstream of this replay.
2. common.py and fit.py build the common-covariance models. global.csv reports mean partial contributions and residual-coordinate permutation tests. axes.csv distinguishes unique (controls-only denominator) and partial (other blocks already included) contributions. The all row compares all six additive terms to the controls. Contributions are conditional and need not sum to the all row. slopes.csv contains standardized signed estimates. Source and biogeographic label combinations enter as indicators. rec describes survey method composition. The main model uses an average normalized tree covariance with fixed lambda 0.5. This is different from taking the median of separate tree fits in release 3.
3. partition.py re-expresses body mass and forearm as two geometric coordinates, tests standardized diet minus upper-use slopes and writes partition.csv. Since mass and forearm are logs, relative mass equals log(mass)/3 minus log(forearm). Allocation equals PH minus MC on the log scale. These are post hoc comparisons. Only the six core cross-response tests are adjusted in this table.
4. special.py recovers the prior uncommitted acoustic analysis in acoustic.csv using the total-length panel. The insect indices come from tools_two_niches_v1 through trait_niche_evolution_v1. Above-canopy scores are region-centred ranks. The 21 and 22 species subsets may overlap, and are not the same as the 48-species panel. See [earlier phylogenetic processing](../trait_niche_evolution_v1/README.md). The original 47.8% result is highly sensitive to diet restrictions.
5. figures.py redraws the figures. check.py tests input identities, table dimensions, four reference acoustic estimates, mean partial contributions and SVG integrity. Random seed 30122026. Input tree averaging is an assumption, not independent replication.

## Interpretation and submission status

The central ecological result is a diet association with phalangeal allocation conditional on total digit ratio, acoustic traits and body dimensions. The interaction test does not establish synergy or compensation. Wing area, loading and bandwidth are not in the six-term comparison. Neither a global causal model nor a validated 3D SDM is fitted. Before submission complete the survey bibliography and record-level permissions, confirm historical name assignments and the component diet definitions, and evaluate an independent dataset with measurements of prey availability and detector performance. No figures or tables should be treated as independent replication of the parent analyses.

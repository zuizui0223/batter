# Diet plant phylogeny and bat digit ratio

Exploratory follow-up to epoch_sister_v1. From this directory with the sibling environmental_ou_v1 and numpy, scipy, pandas installed, run the following using the stored inputs.

```
export OPENBLAS_NUM_THREADS=1
python analysis.py
python local.py
python split.py
python delta.py > delta.txt
python geo.py
```

Optional rebuild of links.csv, plants.csv, units.csv and shared.npz with rdata 1.1.0, from a clean directory without a local pickle cache.

```
curl -fsSL https://raw.githubusercontent.com/zuizui0223/batter/d3735203c314bede88cd7e8426d0ceea2d0d7b54/analysis/continuous_fruit_niche_v1/diet_links.csv.gz -o diet.gz
curl -fsSL https://raw.githubusercontent.com/jinyizju/V.PhyloMaker2/master/data/GBOTB.extended.WP.rda -o tree.rda
sha256sum -c SHA256SUMS
python prep.py
```

Plant backbone: Jin & Qian (2022), V.PhyloMaker2, https://pmc.ncbi.nlm.nih.gov/articles/PMC9363651/ . Branch lengths are used in Myr. Of 278 plants, 167 exact binomials, 108 genus proxies at genus MRCA or the parent of a lone congener, 3 missing. No automatic synonym reconciliation. Proxies have uncertain placement and extend independently to the present. Monophyly of genera is not assumed. Each off-diagonal element of shared.npz is shared root depth in plants.csv order. Groups at 30, 60 and 100 Myr are connected components below each distance threshold. For unplaced species in genus-only and deletion diagnostics, phylogenetic groups are singletons. Treat exact and proxy samples separately.

Reconstruction: 1628 unique bat by plant by unit links in 143 units with measured or compiled species stature. Unit is the inherited source network key, not necessarily a single site or time. 130 unique study labels. Use mean log plant height within unit then equal unit weights per bat, matching all 60 archived values within 0.000051. Stature is not realized feeding height or available crop size. No abundance, exposure or choice model.

## Decomposition

Within each plant group, assign each plant the unweighted mean of distinct plant log heights. Decompose dietary stature into that lineage component and the species deviation. Project both components and log III/V on log mass, family and realm (or mass alone). For each of 20 bat trees reconstruct through-origin BM independent contrasts, split at 10 Ma. Slopes add exactly per tree, not after separate medians. fraction is the median ratio of between to total slopes, not variance explained or a causal share. Near-zero total slopes make this ratio unstable. The permutation test randomly assigns plant heights within each plant clade 4999 times, reusing one shuffle across all units and trees. Test absolute median within slope or the old minus recent within slope. It conditions on plant composition, not geographic availability. Singleton groups have zero within residual. No adjustment for the exploratory comparison grid.

## Within-unit comparisons

Each pair of bat species has one row per shared unit. Restrict plant cross-products to different genera diverging at least 60 or 100 Myr ago. Filtered retains any eligible links, disjoint requires every observed cross-pair in the retained sample to qualify. Gaps are calculated after removing unlinked plants. signed compares log III/V differences to signed log height differences adjusting for log mass difference through the origin. distance uses average absolute cross-plant height difference. centroid uses absolute difference in mean log height. relatedness uses mean plant divergence time. Absolute-gap regressions include an intercept, absolute log mass gap, log(1 + bat split age), and plant divergence time for height endpoints. Each unit has equal total weight. Permute digit ratios at bat species level within family and separately within genus, 4999 times, two-sided. Repeated species retain labels. Pairs classified by median split across trees are not independent nodes. delta.txt compares correlations by age with the same permutation, family then genus. geo.csv uses geocoded units only. Multiple comparisons, uneven diet effort, uncertain plant placement and unobserved alternatives limit interpretation.

## Findings

Genus means retain a median 0.787 of the older slope across trees. The within-genus deviation gives p=0.282. At 60 Myr residual signal depends on matching (p=0.041 including proxies and p=0.175 exact only). In shared units the 100 Myr disjoint sample shows positive signed ordering (r=0.345 versus 0.220 exact only) but little association of absolute centroid gaps (r=0.035 versus 0.062). No robust evidence for convergence across distant plant lineages. The contribution of plant genus composition does not imply that bats with similar digits eat closely related plants.

# Forest31 v6 | Diet size, moth flight and vertical use

Exploratory extension of #195 (981875520f2081203f28b6331cab96f59c05f1aa). Run from this directory with Python, numpy and pandas.

    export OPENBLAS_NUM_THREADS=1
    for f in run joint check bridge; do python "$f.py" || exit 1; done
    sha256sum -c SHA256SUMS

## Sources
- Parent v5 provides bat_traits, named_diet_links and forest_observed_two_layer. Europe is a publication/country string filter in scripts. Unique prey have equal weight within pooled species profiles. Study profiles use source-country units, which need not be single forests or concurrent surveys.
- Logghe et al. https://doi.org/10.15468/75g5z9 (CC BY-NC, retain restrictions). traits.csv contains matched taxa, percentile of Body_size within order in original database and dispersal index. Measurements differ across orders. Rank is neither mass nor energy.
- Jones et al. https://doi.org/10.1002/ece3.1861 Table 3 transcribed to flight.csv, 24 noctuid species, 456 males, flight mill. Speed is mean maximum speed, distance is overnight. Neither measures escape during attack.
- Bracke (2015) Table 6 https://libstore.ugent.be/fulltxt/RUG01/002/216/899/RUG01-002216899_2015_0001_AC.pdf (top ten macro-moths, 586 captures, one tower, mixed attractants). height.csv.gz also includes two source datasets attributed in sources.json. extract.py optionally reconstructs frozen subsets using separately cached archives and pdftotext. Only Belgian capture-weighted heights used for profiles.

## Interpretation
- run.py outputs support, profiles, vertical, effects and within_family. 195 European speed links (21 moth taxa, 25 bats). At >=3 matched moths, upper acoustic share r=.354 (9 bats, 4 forests, 17 records, permutation p=.281). Belgian heights overlap 9 moth taxa, but >=2 matches leaves no within-forest bat comparison. No extrapolation of Belgian abundance to other forests.
- joint.py outputs joint and membership. Compare log peak and log wing terms jointly adjusting log mass, with residual permutations and genus sensitivity. Panel all means European arthropods. At >=3, aspect ratio partial r=-.493 (21 bats), peak r=.230. Multiple endpoints, exploratory nominal tests.
- check.py restricts to insects. Decomposition splits mean rank into reference family mean (unique matched European taxa) and deviation. For >=3 prey, study-country fixed effects, log mass and log peak adjusted slope on log aspect ratio is -.627, split -.004 and -.623. family_null permutes ranks among included prey within order and family 9999 times, preserving the whole link network and shared prey, two-sided around permutation mean. Study p=.0005 (18 bats, 9 units), >=5 p=.002 (15 bats, 8 units). Pooled p=.0101 and .1108. These tests condition on the diet network, do not test bat phylogenetic independence. delete.csv drops a bat or unit at a time.
- bridge.py matches insect diet, complete traits and acoustic observations, requiring two species per forest. First two correlations are species partial correlations as above. Upper-share correlations are marginal after centering within forests with equal forest weight, permuting whole species profiles across bats (9999 draws). At >=3 prey, 13 bats / 5 forests / 29 rows, aspect vs diet -.610, diet vs upper -.275 (p=.371). At >=5, 10 / 4 / 21, -.589 and .012 (p=.976). Threshold changes sample composition. See bridge_rows and leave-forest results in bridge.csv.

No local prey availability denominator, direct detection or capture rates, or within-species diet shifts. Acoustic activity depends on observer detectability. Do not use as calibrated selection, causal mediation, occupancy or as a fitted climate × prey SDM. Keep the 31-forest registry distinct from the eligible subsets.

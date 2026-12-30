# Forest31 fruit height and diet audit

Run bridge.py, sensitivity.py and salto.py here after v11 using Python with pandas, numpy and scipy. Run sha256sum -c SHA256SUMS. The archived inputs fig_crops.csv and salto_diet.csv allow offline reproduction.

## Resource measurements

Shanahan Table 3.2, https://underthebanyan.blog/wp-content/uploads/2010/08/shanahanthesis.pdf (SHA256 c7c86bb6994f6d377fd6d089834a1f9c2bb471077ac935c6d83b4a6e1e141557). Optionally convert via pdftotext -layout to /tmp/fr12/thesis.txt and run prep.py. Added crop counts and daily ripe percentages to the previously available height information. F. sundaica mean lies outside its published range and is excluded from quantity summaries. fig_bounds assumes one average crop per valid taxon, assigning straddling crops wholly below or above each threshold to bracket uncertainty. Neither these hypothetical shares nor the product of mean count and daily ripe fraction describes local density. Exact fruit links from Aziz et al. are deduplicated by bat and plant. Five focal links span three bats and four figs across different localities. No concurrent supply denominator was established for any forest.

Amana records count fruiting plants across habitats. The four-genus grouping scores Ficus and Cecropia as high versus Vismia and Piper. guild4 uses distinct B64C diet links. salto_diet aggregates database/tables/food_links.csv.gz for Salto Morato (Supi et al., https://doi.org/10.1002/oik.11609), summing interactions for those four genera by bat and capture layer, canopy_group counts the first two. Capture layer cannot locate the meal. Exact sign flips compare canopy minus understory shares for species with all three layers. Species-level ranks use all permutations. Diet and capture may share sampling.

## Matched comparisons

Fruit >=50%, known capture effort, mass and digit ratio available, >=3 species per forest. membership.csv.gz repeats cohorts across panels and minimum diet support cutoffs. Each forest receives equal weight. y is the species mean across diet units, invariant across forests. GIFT measures log maximum stature of dietary plants. Tallo measures reference tree heights with different plant coverage. Neither measures crop height. Forest indicators enter all partial correlations, mass adds log body mass, mass_genus also adds genus indicators. Shuffles reassign predictor values consistently by bat across forests, freely or within genus, with two-sided deviations around the permutation mean (9999 draws). These exploratory nominal tests are sensitive to exchangeability with covariates and do not model full phylogeny or correct for multiple comparisons.

GIFT minimum 1, mass adjustment, 17 forests, 23 species, 122 rows. Digit ratio vs stature r=0.714, stature vs upper share 0.577, digit ratio vs upper share 0.558. Both upper-share partial associations weaken when fitted jointly. Removing one genus or forest preserves signs. Matched Tallo results weaken sharply (see sensitivity.csv). No inference of selection, mediation or within-species tracking of changing supply follows from these comparisons.

Run fruit_rank.py for the preferred rank test restricting permutations to the 41 included fruit bats (v11 shuffles across the broader capture pool). Mean rho 0.365 across 22 forests, p 0.0075, within-genus null mean 0.260, centered p 0.1261.

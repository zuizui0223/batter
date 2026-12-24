# Does local context predict expansion or compression?

24 December 2026 · [Hierarchical model](H7.md) · [Scores](food_tests.csv) · [Dyad forecasts](food_predictions.csv) · [Capture uncertainty](food_error.csv) · [Forest omissions](food_loo.csv)

![Gap direction and joint accuracy](food.png)

## Result for the manuscript

When both forests were withheld from the vertical fit, adding a food-height proxy and projected assemblage composition decreased accuracy for the direction of spacing change from 83.3% to 38.9% on common support. Using a local inventory in the same four forests recovered every direction but only half of the comparisons also had both species orderings correct. Across six forests with inventories, the combined model improved gap-change MAE from 0.175 to 0.140 in upper-share units, while joint accuracy fell from 71.1% to 47.8%. Inventory alone gave similar MAE (0.144) and slightly higher directional accuracy (77.8% versus 76.7%). The data provide no clear incremental directional skill for the food proxy. Local fruit availability remains untested.

| Information | Forests | Forest pairs | Comparisons | Baseline | Food only | Community only | Both | Both with correct ranks |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Projected |4|6|12|83.3|66.7|38.9|38.9|38.9|
| Inventory on identical subset |4|6|12|83.3|66.7|94.4|100.0|50.0|
| Inventory |6|15|31|71.1|63.3|77.8|76.7|47.8|

Percentages weight comparisons within panel pairs, then panel pairs within forest pairs, then forest pairs equally. All three rows contain just three distinct dyads among Artibeus lituratus, Carollia perspicillata and Sturnira lilium. The six-forest counts are 15, 10 and 6 for those combinations in order. Forests and species recur. These are exploratory contrasts, with no independent replication implied. Projected support comprises BDFFP, Mocoa, Paranapiacaba and SaltoMorato. The inventory adds Paracou and RioDoce.

## Estimand and checks

The parent hierarchy has 10 eligible forests. Each comparison uses a single fit on the other eight. Predictions precede selection of dyads whose observed order was retained. For each forest the gap is the absolute difference between effort-adjusted upper shares. A positive second-minus-first difference denotes expansion. Joint success requires both species orderings and the sign of this change. Conditioning on observed rank stability limits inference to that subset. Seven 5 m allocations span 0–35 m, but observations constrain only a two-stratum contrast. These results do not validate distances in metres.

The reduced baseline includes digit ratio, acoustic PC1, upper density, PC1 by density, local GEDI profiles and the parent random effects. The beta-binomial observation model uses rho 0.02 and 1,200 Laplace-based draws per fold. With the fuller parent adjustment, projected accuracy also dropped (72.2% to 33.3%). Altering held-out responses and effort in BDFFP and SaltoMorato left both combined forecasts unchanged with covariates fixed. This check cannot establish independence of inventory membership.

In 4,000 draws from a separate capture-only reference with uniform upper-share prior and rho 0.02, keeping the observed stable set fixed, mean directional accuracy was 63.3% versus 34.8% for baseline versus projected combination in four forests and 62.3% versus 68.2% for baseline versus inventory combination in six. Inventory alone reached 70.2%. The combined inventory model beat baseline MAE in 65.3% of draws. These quantify capture uncertainty conditional on fitted predictions, excluding uncertainty from sampling forests or choosing models. The omission table deletes edges touching one forest at scoring time.

Expanding the box half-width to 25 km changed support. Projected accuracy tied baseline at 53.3% across six forests. In eight inventory forests accuracy rose from 51.8% to 82.1%, similar to inventory alone (81.5%). This contrast confounds spatial extent and sample membership. Excluding all three focal species from the inventory kernel and changing normalization gave 61.1% with food at 10 km. An effect of independent third species is unresolved.

## Covariates and provenance

- [Five dietary sources](food_sources.tsv) inform [study-balanced weights](food_weights.csv) within the five genera, with seven matched bats among 23. Links are pooled across studies, excluding the single-genus L source. They may overlap target regions. Direct local diet summaries lack matched vertical fruit supply.
- [GBIF occurrence search](https://api.gbif.org/v1/occurrence/search) via [gather.py](gather.py) yielded [aggregate genus counts](food_gbif.csv) in approximate rectangular boxes around sites.csv, without a date filter, excluding flagged geospatial issues. The 10 km half-width boxes contain 1,041 records in total. Require at least ten and both groups present. Records depend on collection effort. Assume Ficus and Cecropia above 10 m and Piper, Solanum and Vismia below, multiply diet weights by log(1 + records), sum by group and distribute by local GEDI PAVD. The weighted height centroid is a scenario predictor. No genus-specific fruit heights, crop sizes or phenology were measured.
- For focal log digit ratio D, average (D − D_other) times a Gaussian kernel of width 0.1 over other taxa with digit data, using existing horizontal scores H or equal weights for the [observed roster](food_inventory.csv). The roster may include the partner and originate from the same capture campaigns. Its composition depends on sampling and archive inclusion. H remains fixed throughout vertical validation.
- [Covariates](food_context.csv) are centered within species over training landscapes, scaled by pooled training SD, clipped at ±2.5 and added to the vertical tilt. Missing deviations enter as zero. Main comparisons require matched data. The all scope includes fallback predictions. Compare model IDs only within aligned scopes.

## Replay

Run in this directory with the parent dependencies and archived input summaries. Optional prep_food.py takes the extracted BatVertical_resources_v1 directory (archive SHA256 378c550f990514bdcb0feca1c4a469d73c72b38a4759172589af89eb9d78cd49). Refreshing live GBIF queries may change results.

~~~sh
export OPENBLAS_NUM_THREADS=1
python h7.py
python h7_score.py
python food_h7.py
python food_score.py
python food_verify.py
python food_plot.py
~~~

IDs −7, −2 and −1 correspond to reduced, history and full parent models. IDs 0–4 are food only, projected community only and combined projected at 10, 5 and 25 km. ID 5 uses inventory and food at 10 km. IDs 6–9 alter candidate pool, plant weights, split height or parent specification. IDs 10–16 are inventory alone, inventory plus 25 km food, third species with and without food, inventory with flat plant multipliers, inventory plus 5 km food and 25 km food alone. See [design](food_h7.py) for exact definitions. Scopes 10H and 10known use projected and inventory coverage respectively. [Projected profiles](food_projected.csv) and [inventory profiles](food_known_cube.csv) use single forest holdouts on observed rows. Layer scores sum to H where available. Pair forecasts use simultaneous double holdouts.

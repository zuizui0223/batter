# V2 ten-taxon two-layer extension — execution decision, 2026-12-02 JST

Frozen score design: 8c29a67f71da04a15ffa9a19554a9ecb39456e9a. **H1 incremental R50/PAVD NOT ADMITTED; QBM two-layer transfer promising on this archived roster, eligible as a provisional conditional allocation model only. No integrated cube or absolute occupancy.** New analysis of same archives, not independent ecological replication.

## Horizontal
Exact original sampler and common environmental support: 10,673 comparisons / 38 blocks / 36 providers / 706 groups / 775 cells, 10 taxa. Refit 10 taxa, not test-only restriction of 14-taxon model. Spatial 5/5 eligible; strict 12/13, 7,329 comparisons / 34 blocks / 27 providers / 403 groups / 552 cells (68.67% coverage); block1_source5 stopped (2 test blocks). All ten scored taxa. Baseline TLG log score -.673536 spatial, -.664226 strict, above neutral -.693147 in both; TLG retains climate, terrain, leaf/landcover, canopy and original GEDI summary controls, not a climate-only baseline.
|Increment|Spatial gain|Strict gain|Strict conditional block 95% interval|Positive strict folds|Decision|
|---|---:|---:|---|---:|---|
|R50|-.00083015|-.00058356|[-.00519720,.00550263]|2/12|fail|
|PAVD|-.00114584|-.00099275|[-.00437922,.00229957]|4/12|fail|
|Both|-.00192766|-.00148368|[-.00736715,.00502761]|3/12|fail|
Group/block direct re-aggregation agrees within 9e-16, max fit gradient 1.66e-6. Initial wrapper had missing math import, fixed before scores; execution completed. Failure is not evidence of no biological role for structure and does not invalidate the distinct 14-taxon earlier result. Pair conditional records do not identify marginal occupancy or occurrence intensity.

## Vertical
Source field_match.csv blob 1e51992869f51d50fad44c9f3e2b24d0f07f9e27; extracted acoustic roster CSV exact CRC32 98055e85, 1,691 bytes. >=5 endpoint records: 20 species-forest panels, 10 taxa, 5 forests; 17 known-species panels (7 repeated taxa). All taxa match the 20-tree expanded_node_ages.npz (blob da1ca7f64e0633a12265c6dfad69e2f06e15d932; member CRC verified; min eigenvalue of blended covariance .53528). Fixed priors and effort offset, forest-equal and within-forest species-equal cross entropy. 189 validation model fits (Q0 analytic), independent Newton and BFGS max logit disagreement 3.77e-7, finite difference gradient error 1.67e-11, max gradient 9.44e-13; score reconstruction <=8.89e-16.
|Setting|Panels|Taxa|Forests|Q0|Qmean|Qspecies|QBM|
|---|---:|---:|---:|---:|---:|---:|---:|
|Primary forest, all|20|10|5|.693147|.698055|.681747|.648370|
|Primary forest, known|17|7|5|.693147|.678612|.664481|.643914|
|Primary forest + species|20|10|5|.693147|.720632|.708296|.590908|
|Minimum10 forest, known|5|2|3|.693147|.440552|.396063|.386663|
|Minimum10 forest + species|12|9|4|.693147|.646844|.594965|.494095|
|In-domain forest, known|14|6|4|.693147|.666712|.650106|.637064|
|In-domain forest + species|18|10|4|.693147|.715283|.699010|.612930|

QBM beats Qspecies in 5/5 primary forests in both known and cold-start checks; cold-start mean loss reduction 16.57%, all five also beat equal allocation. Delete-one-forest cold-start difference QBM-Qspecies [-.136088,-.101069]. In-domain all-panel QBM vs Q0 delete-one-forest interval crosses zero; known and cold-start checks more favorable. Apennines known-species QBM loss .812416 > neutral .693147. Five heterogeneous forests insufficient for confirmatory generalization; no claimed mechanism from changing layer resolution because rosters and study support changed. Holding out a species and forest per test panel, not holding out entire clades. Primary result on reused archived data and fixed mixed covariance, not a proven global phylogenetic predictor. QBM is a candidate to test on independent forest data, not direct species flight-height. Nominal equal effort and detection differences remain; upper stratum varies among surveys, no continuous 2m interpolation.

Full-data descriptive scenario profiles (equal-effort upper share; leave-one-forest min/max, not CI):
|species|q upper|range|
|---|---:|---|
|Eptesicus serotinus|.497|.277–.595|
|Myotis daubentonii|.152|.113–.251|
|M. emarginatus|.444|.367–.507|
|M. myotis|.224|.091–.288|
|M. mystacinus|.214|.192–.363|
|M. nattereri|.112|.086–.130|
|Nyctalus leisleri|.633|.588–.726|
|Pipistrellus kuhlii|.534|.499–.659|
|P. nathusii|.738|.436–.834|
|Vespertilio murinus|.880|.488–.904|

## Custody and next decision
Actual local package v2_two_layer_reproduction.zip, 638123 bytes, SHA256 283462ad9e6fa27115b4dabcd956f1f283f43d7552fe1cb0b1feecf73bfc6bdd, 15 members, CRC pass. Contains exact executed scripts (including previous H1 reconstruction), checked field subset, support/fold predictions, all Q validation predictions and full-fit profile scenarios; five source archives not bundled, instructions and hashes supplied. receipt.json SHA256 1cf9c0d0808377496c0cf509f7982c204b8d2bdabf2bee1878c59f2fe8ebc1d2; horizontal_result.json c06d3c94c378ef7d59e63ba519b6d5e3157b2e9169dc187b23cbb088a0c0270f; vertical_result.json 06e63a68b5a82a2b309ce7af070267c7ec630a64bad04ab737e04fe9ab314f75; q_profiles.csv c69de261a1b49aae8ee8c675a011cb63479427116ebc27c01be01f28bd8637db. ZIP supplied in chat; not uploaded as binary to GitHub. No main merge. Next: fit a distinct availability-aware relative horizontal species intensity model on common taxa, with explicit effort/availability and joint source/spatial holdouts; assess whether the horizontal estimand can be combined with QBM under common spatial support. Retain H1 failure; no arbitrary multiplication of range scores by conditional pair odds. Independent layer validation needed. End.
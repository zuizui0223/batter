# V2 availability-conditioned horizontal model — decision 2026-12-02 JST

**NOT ADMITTED.** Neither independent non-target reference nor nonfocal reference supports adding the environment to a recording-opportunity baseline in simultaneous leave-physical-block and provider-out transfer. The original H1 and two-layer QBM decisions stand. No integrated cube or calibrated occurrence intensity.

Design a4d7a61c2422e3d9fb5f3e080f084c201d9e92d2; bounded sensitivity fixed at c4a08a48d10e87326b184539c6050444259621fc after original outcomes but before bounded scores. Same five source ZIPs verified as prior H1, 1,587 common-support cells, 1,638 focal species-cell-provider-year incidences. Reference cells must have independent records of non-target bats (external16) or any nonfocal bat (nonfocal25). Effort proxy is number of distinct OTHER recorded taxa, not number of visits, total records, or known effort. Condition on positive focal records and candidate set. Cannot infer absences, accessibility, true occupancy, or absolute intensity. Original strict H1 hash-fold support stop remains.

| reference | co-recorded focal incidences | admitted focal hits before CV | scored groups/hits | species | blocks/providers |
|---|---:|---:|---:|---:|---:|
| external16 |617|468|134/411|7|15/9|
| nonfocal25 |996|834|224/828|9|21/15|

Scored coverage of all 1,638 focal incidences 25.1% and 50.5%. The seven and nine species are supported by the frozen minimum training condition; no ten-taxon horizontal claim.

## Unbounded primary (block then species then group equal log loss)
|model|external16|nonfocal25|
|---|---:|---:|
|U uniform|2.318093|2.363438|
|E other-taxa richness fixed offset|2.188684|2.122344|
|C E+climate|2.473213|2.160396|
|B E+conventional full environmental baseline|3.118537|2.704126|
|R B+R50|3.100073|2.714529|
|P B+PAVD|3.187658|2.694855|
|RP B+both|3.156726|2.712405|

B relative to E gains (positive improves) -.929853 [-1.750239,-.276490], -.581782 [-1.322515,-.079854]; R relative to B +.018464 [.000995,.037043], -.010404 [-.028002,.003406]. Conditional block resampling intervals; only 9/15, 8/21 positive blocks for R. E vs U positive mean .129408 and .241094 but only 11/15 and 13/21 blocks positive, below 80% gate; do not claim validated effort proxy or causal sampling correction. All environment increments fail joint screens. Without offset full environmental baseline still worse than uniform.

## Post-primary extrapolation diagnosis and fixed bounded sensitivity
Positive-cell fraction outside at least one training feature range (block-weighted) .54009/.48907; extreme excess in worldcover class 20 shrubland fraction 623.10/793.87 training SD, also precipitation bio12 19.41/28.25 SD. Diagnostic correlation between outside fraction and B-E gain differs by reference (-.872/-.023), no causal or general relationship claimed. Bounded model clips all environmental features to training unique-cell min/max for same species, changes only predictions, no dropped evaluation or altered priors. Scores:
|model|external16|nonfocal25|
|---|---:|---:|
|E unchanged|2.188684|2.122344|
|C bounded|2.332712|2.100149|
|B bounded|2.613171|2.244823|
|R bounded|2.597122|2.254921|
|P bounded|2.623987|2.255681|
|RP bounded|2.610923|2.268075|

B absolute loss decreases .505366/.459303 (16.2%/17.0%) with clipping, but B-E remains negative -.424487 [-.818352,-.118698], -.122479 [-.237224,-.006522]. Bounded C-E negative in primary, +.022194 in sensitivity but interval crosses zero. R increment does not pass. No rescue of primary gate. This diagnosis suggests extrapolation contributes to failure but is not sufficient to account for it.

## Reproduction
1,593 optimized fits per unbounded and bounded run (3,186 total, same training fits repeated for bounded diagnostics), max abs gradient 1.248e-6, finite difference check 1.839e-10, max probability sum error 8.882e-16, independent explicit group/species/block aggregation discrepancy <=8.882e-16. Initial per-group objective run hit runtime cap after external16; vectorized same objective, reproduced all eleven external16 scores within 8.06e-11 and completed both definitions. Actual local v2_availability_reproduction.zip 1,825,548 bytes SHA256 81c78b03e111567d3009c1233f705fdce0da102db5ec6994045657e2fe9b3d9b, 24 members CRC pass. Contains support, exact executed scripts, held probabilities/scores, feature diagnostics, results and receipt; original five ZIPs not bundled. result.json SHA256 cc081185187a8f0f7853af9e69a11565830802ab7b78e475ed12ba629067d576; bounded_result.json 088afc6595cb3baa69ae74365134a0591c5d4145ac6528b3875fc2a49a581135. Binary ZIP delivered in chat, not committed. No main merge.

Next: independent European in-domain repeated acoustic surveys with actual detector-nights/species detection/non-detection protocol and matched environment, audit exact ten-taxon support and holdouts before fitting; hierarchical occupancy or conditional detection model only if repeated efforts identifiable. Alternatively separate supervised range-map-label model (not local use) can provide explicit potential-distribution scenario, not a substitute validation. Do not multiply QBM by failed model or observational richness proxy to claim biological 3D SDM. Retain QBM as provisional two-layer component.
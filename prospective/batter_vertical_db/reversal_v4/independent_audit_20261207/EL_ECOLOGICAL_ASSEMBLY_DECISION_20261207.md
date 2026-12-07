# EL ecological decision: nested composition versus within-taxon redistribution
2026-12-07, retrospective diagnostic on archived sources. No new field observations.

## Direct local interaction: support stop
The country-matched capture audit has 6 clean congeneric same-strategy pairs with co-recorded versus unrecorded contrasts (9 without exclusions). Non-record is not competitor absence. In the Nouragues hourly table, at cutoff 1, 5 pairs and 4 dates permit conditional allocation variation; no congeneric pair. With consistent independent donor direction in >=2 forests, only 1 pair / 1 date remains. No interaction coefficient, no test of ecological character displacement, and no conclusion about absence of competition.

## Nested community decomposition
At nominal effort standardization, all seven primary habitat contrasts show larger C=G+S than V, where G is between-genus recorded composition, S species composition within genus, and V within-shared-species layer allocation. Mean of contrast-specific fractions (not a pooled distance):
- Pinkaiti: G 65.945%, S 14.941%, V 19.114% (1 contrasts).
- Caparu: G 46.413%, S 17.562%, V 36.025% (3 contrasts).
- Amana: G 48.584%, S 31.187%, V 20.229% (3 contrasts).
The habitat contrasts belong to three landscape sources. They are not seven independent replicates. Nominal layer effort does not calibrate species-specific detection. Species unrecorded in a panel do not prove biological disappearance. The decomposition is observational, not a phylogenetic variance decomposition.

Raw count and deterministic cap30 comparisons retain C>V in 7/7. Pooled-count>=10 sensitivity has one unsupported empty Caparu contrast, two Caparu contrasts with V>C (69.875% and 95.419%, 3 and 2 shared taxa); the remaining 4 comparisons retain C>V. Amana temporal sensitivity is V=37.885% for all taxa and 61.178% for pooled>=10. Madre Selva confounded and BDFFP incomplete four-layer subset are not primary replicates.

## Finite-count references, two different conditioning schemes
A) Fix per-species panel totals and pooled per-species layer totals, with known effort odds, as in the primary protocol. Amana terra firme vs igapo dry-season V=.14457054, null mean .05005062, nominal upper-tail fraction .0002. Other Amana dry habitat contrasts nominal tails .046 and .0224. These are not calibrated biological p values, nor independent replicates. The Pinkaiti V tail .051 and Caparu .7436/.1028/.100. Amana dry-to-wet within terra firme (separate temporal sensitivity) V=.09688195 vs null mean .05718585, upper tail .0048. 
B) Fix pooled taxon-by-layer counts and each panel's layer totals (the added retrospective composition-null diagnostic). This preserves common layer shifts and randomizes taxon identities within each layer. All seven full comparisons have positive excess C relative to simulated means, and excess C exceeds excess V in seven of seven. Four comparisons (Pinkaiti and the three Amana dry habitat contrasts) have nominal C-V upper-tail fractions <=.002; three Caparu contrasts do not. Cap30 retains the excess ordering in seven of seven; pooled>=10 does not retain it in the two informative Caparu contrasts. Under B, Amana terra firme vs igapo V=.14457, excess=.09192, tail .0002, and C=.29054, excess=.16705, tail .0002. This does not establish a particular mechanism, as detection and net placement remain unmeasured. No combined inferential p value, no claim of adaptive evolution. Both references assume exchangeable capture records conditional on specified margins; no net-night dependence calibration.

## Decision
Promote only the bounded ecological result: habitat-associated changes in recorded layered assemblages are mainly carried by recorded taxonomic composition across the full rosters; a persistent within-species allocation component is evident for a subset of contrasts, and can dominate on restricted common/abundant taxa. The strongest example of taxonomic composition change beyond the sampling reference is Pinkaiti/Amana; evidence for within-species allocation change beyond both reference schemes is Amana terra firme–igapo. This supports a testable assembly-versus-flexibility hypothesis rather than fixed ranks or demonstrated evolutionary constraint. Next decisive step: independent habitat contrasts with matched effort and repeated individual or net-night data, and a phylogeny-aware test of whether clade-associated height affinities predict the compositional changes before observing held habitat layers. No production SDM change.

## Provenance
- primary: el_assembly_redistribution_primary.json blob bf1ff353896ffe2304fb6722bcc7aeeaf790d526, script el_assembly_redistribution.mjs
- sensitivity: el_assembly_redistribution_sensitivity.json blob 2d0ee3802a6ed25396ed4b13cd109588dafd6935, script el_assembly_redistribution_sensitivity.mjs. Original all-setting execution halted on empty panel; guard marks structural stop, no score imputed.
- composition null: el_assembly_composition_null.json blob 85c23ca5ac403f433250a71e2c1c4dec686f2278, script el_assembly_composition_null.mjs. 80 observed component replays, maximum discrepancy 1.1102230246251565e-16; 99980 simulated contrasts, max closure discrepancy 2.220446049250313e-16.
- interaction: el_local_interaction_support.json blob 89969dd53b7960474843b4fb320a3b22cc323436, script el_local_interaction_support.mjs.
Executed in connector JavaScript runtime. Standalone Node CLI not separately run. Protocols were fixed before the respective new score computations, after archive inspection and known prior outcomes; retrospective.

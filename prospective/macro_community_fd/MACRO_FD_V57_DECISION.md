# V57 decision — CEILING_COMPLETE, necessary support FAIL (2026-12-01 JST)

Frozen contract 4dd21ca037b7bce55332719db090e9fbd3b5d9bf; implementation e300362873b6c855ed77894cfb43ca4507ffb0c4; workflow be87c8decd92ef305ed68cfa19a7911d9b141511. Run [46579112065](https://github.com/zuizui0223/batter/actions/runs/46579112065) succeeded. Artifact 15454087974, 6006 bytes; independently downloaded ZIP SHA256 e3de50dfb74665824d86e6a080a760a9aab2b8e6ef6d13708e0e4be180f959c0 matches registry, CRC clean; member macro_fd_v57_result.json 88070 bytes SHA256 7611b09979ca5afa2382fa7c473e0413638f6cf304445fbce01cc1bfdf2b9d92. All original V54A source, extraction, flags, period counts and legacy ID replays passed in runner; 635 original species-region-method support rows exactly reproduced. Primary sample 295636 records, 618 species, 20918 unique 1km cells, 296 providers. No environmental response or ecological scoring.

| Region | geographic-only species ceiling | matched species ceiling | matched genera | existing V34 matched species |
|---|---:|---:|---:|---:|
| Europe |20|15|9|12|
| North America |9|0|0|0|
| East Asia |1|0|0|0|
| South America |11|4|2|2|
| Africa |1|0|0|0|
| Australasia |29|12|7|7|
| Outside six boxes |1|0|0|0|

Geographic-only upper bound 71 distinct species/37 genera (72 species-region rows). Matched upper bound 31 species/18 genera, only two qualifying regions (Europe and Australasia); union 27 species/16 genera in those two. Acoustic/known-method ceiling 9 species/8 genera; capture+specimen 0 even on geographic-only eligibility. Method intersection 0. Unknown-method ceiling 25 species/16 genera (not verified nonacoustic). Ten additional species could enter matched support if all traits existed; three are Pteropus (no assumption of comparable echolocation traits). This oracle deliberately grants all taxa complete comparable traits, no family or focal-exclusion constraints, no forest-raster mask. It still fails the necessary >=40 taxa, >=20 genera, >=4 region gate, and method robustness is impossible under the same observed-record design. Neither global counts nor hypothetical additions are new biological evidence.

Decision: close trait acquisition aimed at rescuing V54A on this fixed snapshot and unchanged comparison design. No new fitted endpoint, no threshold relaxation, no reclassification of unknown methods based solely on dataset title, no claim that larger or better designed occurrence datasets could never support the question. Distinguish support STOP from V55B's actually scored FAIL. Further work must have a substantively new data source/estimand rather than repeated rescue of sensory superiority. No main merge or submission.

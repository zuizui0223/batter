# MR6 executed decision — taxonomic recovery improves, strict novel-taxon enrichment remains support-limited

2026-12-06 JST. Frozen protocol03fb1446456ec41792219e893f4e2150b953e6f0; code504fb09423ac6293c48c37b79f34c379025dc5fa; execution commit c534878bbaea8c61e6379aa9d81abd4eaaf14bcd. Run47640507329/job146053575105 SUCCESS on first execution. Artifact15983807703 SHA256 27b1b77449a8df8116ebc6916eb6a6f21dcf6b3b9f2573c4388be6d42024443e. Archived exact JSON in c088efba531c3c6e8cb63f0bee0877e9058af22b. All MR5 primary co-recorded subset link identities, source exclusions and species recovery rates replayed. No prior fits rerun.

## Held recorded taxa, primary expanded individual bat units
Equal broad-group -> reference-region unit -> bat -> plant weights; same denominators across taxonomic levels.
| | New World | Old World |
|---|---:|---:|
| Target candidate bat-units |81|74|
| Eligible bat-units / bats / refs / groups |56/12/33/7|24/5/23/7|
| Distinct recorded link-unit rows / unique plants |444/165|308/172|
| Full species recovery |27.2711%|32.6372%|
| Full genus recovery |76.6686%|41.8543%|
| Full family recovery |81.7318%|58.0631%|
| Region-filtered external species recovery |22.4489%|18.5287%|
| Region-filtered external genus recovery |64.5676%|27.7458%|
| Region-filtered external family recovery |72.7961%|42.6809%|
| Full genus-only contribution |49.3975 points|9.2171 points|
| Full family-only contribution |5.0632 points|16.2088 points|

MR5 exact nested subset, equal bat-unit weights: NW18.8361% species ->66.3657% genus ->73.0951% family; OW14.4841% ->16.8651% ->33.6905%. Thus increased recovery does not solely result from the expanded MR6 cohort. Alternative bat and bat-unit weighting retained; no causal lineage comparison.

## Novel target taxa compared with source-known conditional reference
Primary matched reference conditions on target native-group availability, native checklist breadth bin, and other-bat recorded popularity bin from region-excluded training. NW241/345 novel links, 49 bat-units, 11 bats, 27 refs, 4 groups, 41.1896% original novel weight. Observed genus recovery60.7066% vs expected41.6506% (excess+19.0560 points); family69.6419% vs57.2823% (+12.3597). Three of four groups positive; all leave-one-group aggregate excesses positive. However both fail frozen >=5 groups and >=80% weighted coverage. OW196/243 novel links,22 units,5 bats,21 refs,7 groups,68.7907% weight. Genus13.4346% vs19.5426% (excess-6.1080 points); family36.9824% vs38.8181% (-1.8357). Both fail coverage and species gates. No primary cross-lineage recurrence.

NW relaxed availability+breadth match (without popularity) primary min3: coverage79.7262%, excess+16.2531 genus, +12.2876 family; below frozen80% gate, not rounded into pass. Prespecified double sensitivity min2 plus relaxed match: 85.6393% coverage, 13 bats,37 refs,7 groups; genus58.8976% vs41.3854% (+17.5122 points), positive6/7 groups, all leave-one-group positive; family68.5012% vs55.0044% (+13.4968), positive5/7. Both sensitivity screens pass descriptively, NOT primary promotion. OW no qualifying screen. Within-family genus diagnostic primary NW83 links/6 bats/4 groups/14.3007% coverage, excess+1.6010 points; OW15 links/2 bats/3 groups/8.9087% coverage, excess-42.6901 points; both support stops. No p-values.

Decision: TAXONOMIC_RECOVERY_DESCRIPTIVE_RETAIN; STRICT_NOVEL_TAXON_ENRICHMENT_SUPPORT_STOP; NW_RELAXED_MIN2_SCREEN_POSITIVE_ONLY. Do not call raw recovery an evolutionary signal or functional substitutability: larger taxonomic grains mechanically increase match probability, and the reference uses source-known plants (including held taxa), not all flora. Differences in compilation, region, diet list size, or species composition can explain lineage contrast. Next distinct task: independently measured fruit traits and conditional genus/family baseline for exact-species-novel held partners; check support before any functional claim. If fruit trait coverage is inadequate, stop functional proxy fitting. MR1 mapped-range result unaffected. Main unchanged.

# V49b reciprocal-range observed-label sorting — completed support audit (2026-12-02 JST)

Protocol 68a2c80e1771384c108e63c2b72010565144bb3d, frozen before scoring. Executed locally with the six pinned ZIP files, all SHA256 and CRC checked; exact original V49 62681 pairs / 57 blocks / 51 providers / 16 taxa / 2093 compared cells reproduced. Executable range_admissible_sorting.py SHA256 64632b59b3bcee5bd84babd2a1a2e050cbd6d53a0436a9e2c0d1904f66b30c1b, output range_admissible_sorting_result.json (169206 bytes) SHA256 bf7dc45b732926da8da48ef59627b240efd92ad5eea4c3b1a2094ee820a023d3. Code and JSON delivered in chat, not committed as raw observations or claimed as a CI run. Source record counts and original frozen joins verified; native grid canonical hash 863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f. First local launcher did not start (streaming unsupported); regular local execution succeeded. Post-audit support-only ceiling was added without fitting or changing gates.

## Findings
Among 2413 original candidate 1km cells, 2030 fully contained in a native 12km cell, 739 contained in the forest-screened European availability grid. 14 exact common species, Tadarida teniotis and Myotis mystacinus not in the existing 160-taxon MDD mask. No new taxonomic assignments.

| Stage | Pairs | 200km blocks | Providers | Original equal-block/group/pair weight retained |
|---|---:|---:|---:|---:|
| Original | 62681 | 57 | 51 | 100% |
| Both taxa exact MDD names | 53663 | 54 | 50 | 79.08% |
| Plus both 1km cells fully contained | 39381 | 48 | 45 | 53.04% |
| Both native forest-screened cells mapped | 6945 | 35 | 26 | 13.85% |
| Four memberships unambiguous (24km guard) | 6223 | 31 | 22 | 10.08% |
| Both orientations mapped in range | 5875 | 31 | 22 | 9.82% |

Within the 6223 resolved comparisons, 5875 reciprocal (94.41% of rows), 348 neither, zero own-only and zero swap-only. On original pair weights renormalized within the resolved set, reciprocal 97.42%. This is only the selected 10.08% of original weight, not evidence that geography is unimportant generally. Among resolved endpoints, weighted outside membership 1.30%. Guard12 resolved 6528, reciprocal 6166, neither 355, swapped-only 7, own-only 0; observed positive records can disagree with mapped potential range and are not certain absence. Same-native-cell reciprocal 1274 pairs/22 blocks/21 providers at guard24, 1439/24/21 guard12. Pair count does not measure independent records.

## Frozen prediction support
All 18 prescribed cohort x split tests SUPPORT_STOP, zero ecological scores. Guard24 reciprocal 200km: 4/5 folds, last 55 test pairs (<100), eligible 5820/5875. 400km: 3/5 folds, 11 blocks, 4064 eligible (69.17%), below 15 blocks/70%. Strict 200km x provider: 6 admitted intersections (<10), 9 providers (<10), 5402 eligible. Neither same-cell nor guard12 sensitivities admit. No model fitting; not a negative structural effect. Pure explicit method keyword support in reciprocal rows: acoustic 159 pairs, 2 blocks, 1 provider, 10 taxa; capture 0. No method-adjusted selection estimate.

## Support-only diagnostic
Main loss is existing mask being restricted to GEDI 12km forest/quality support, rather than unambiguous membership. The 39381 name- and geometry-compatible pairs would be available to query if extending exact MDD polygon membership outside that mask. Optimistic ceiling excludes every known outside membership, assumes all remaining unknown memberships could be inside: 39001 pairs/48 blocks/45 providers/14 taxa, 52.54% original weight. With this hypothetical set, all count gates pass at 200km (5 folds, 48 blocks) and 400km (5 folds, 22 blocks), and strict (17 intersections, 38139 pairs/48 blocks/37 providers, 97.79% coverage). This is a conditional support upper bound for this optimistic cohort, not acquired new data, actual eligible pairs or proof a subset would pass. Do not impute unknown memberships or loosen gates. Exact next data input: original MDD polygon geometry (DOI 10.5281/zenodo.6644198) for the 14 exact mapped species, evaluated at aligned cells without the unrelated native 12km GEDI forest-screen mask, while preserving V49's original 1km forest support and 24km boundary ambiguity definition. Source archive is large; use previously verified source provenance and authorized access, stop on denial. Freeze separately before membership extraction and scores. Even with restored mapping, GBIF observation method/effort remains insufficient for causal detection correction. No main merge.

# V54A decision — PRE_ENVIRONMENT_SUPPORT_STOP (2026-12-01 JST)

Frozen contract 23bebe07b9b6870d0596558fe10beb28e4410bc6. Initial run 46546189692 stopped on the third object's legacy Europe ID comparison; exact V44 whitelist lacked MD and MC in V54A. Repair 27358152115b1c62117f4ac513eb1d36b8dafd22 restores original whitelist and records ID differences before assertion; workflow b76d7c81d9c9fda2bbe0337f00cd4bc0ce179245. Authoritative run [46546473914](https://github.com/zuizui0223/batter/actions/runs/46546473914) succeeded, actual stage PRE_ENVIRONMENT_SUPPORT_STOP. Artifact 15438379324, 30569 bytes, independently downloaded and verified ZIP SHA256 99dac92d294802ad6c708e38494c92e958ab6de5c520e404cc3b3f87c14f0003, CRC clean; JSON 733669 bytes SHA256 81bcd5df6c4a6e1196a82232cd9d550f9d7919fb83267b1071528481f3ec523d. All eight source objects size/ETag verified. Old Europe per-object exact GBIF IDs reproduced, counts Europe 219960, North America 5514, East Asia 389; Europe flags 684 roost/0 captive exactly replayed. No relaxation of global extraction or support.

Global extraction 612656 records; contemporaneous 386515, post 226141. After explicit context screen 379326 contemporaneous records, 618 exact species, 331 providers globally; post 222825. Primary GEDI latitude domain 295636 records, 20918 unique 1km cells, 618 species, 296 providers. Method counts unknown 282533 (95.56%), explicit acoustic 7644, capture 4224, specimen 1231, mixed 4. Method categories derive from text and basis, not independently validated identification method; unknown is not non-acoustic. Records not independent individuals. No forest raster join.

| Region | geographic upper bound species | matched target-group species | matched after focal exclusion |
|---|---:|---:|---:|
| Europe |16|12|9|
| North America |6|0|0|
| East Asia |0|0|0|
| South America |8|2|2|
| Africa |1|0|0|
| Australasia |14|7|7|
| other |0|0|0|

Geographic-only upper bound 44 unique trait-matched species/29 genera/7 families (after exclusion 39/27/6). Matched support 21/13/4, after exclusion 18/11/3; no common qualifying region. 45738 deduplicated label rows, 16465 matched focal rows, 978 qualified focal strata. Acoustic 6 eligible taxa; capture+specimen 0; common-method 0. <=500m sensitivity 19/17 species, post-period 20/17, both fail. No ecological response, fit, or performance score; do not pool post-period, remove method strata, relax gates, or equate target-group matching with detection correction.

Close V54A. V50/V51 boundary and V52A support stops unchanged. User explicitly proposed a distinct fallback: whole mapped within-region forest structure mean versus regional forest mean, no local range-edge contrast. If pursued, freeze V55 separately as an area-weighted potential-range association, using existing admitted geometry and environmental mask, climate/geography controls, no use as a rescue of actual record-based inference. No merge or submission.

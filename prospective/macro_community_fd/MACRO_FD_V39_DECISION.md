# V39 exact capture trait gap and overlap — decision

Completed support audit, no ecological effect estimated. Protocol 0be7feb64be3183f40fd0fe423b95228e4bd24be; code 312ccb08e5bd00dc565789eb90a84f609d81b858; workflow fe030368a249c1ba5dbbb8e3576edfb5360c439c; run 46273822508, job 141380437357 success. Artifact 15314878169 ZIP 5939 bytes SHA256 a22765bfbbe7f086bbfbf5a059f376d8c049a78fc66e2c283015c9f7f72a5f69 independently verified locally; CRC passed. Member macro_fd_v39_result.json 45567 bytes SHA256 cd73b3487da687bb9d2b3e289be48095d069f97292b8a6d0d14e2f590855f7b8. COMPLETE_GAP_AUDIT.

108 distinct positive exact species across capture 348/515/516/675/834: 35 physical (AR/WL and mass), 51 acoustic, 83 strategy, 91 range, 19 joint. Counts overlap; missing physical 73, acoustic 57, strategy 25, range 17. All same fixed V38 source and V36 trait gates. 

| study | observed species | complete | fill physical only | fill acoustic only | fill both | eligible coordinate-years original / fill both / all |
|---|---:|---:|---:|---:|---:|---|
| 348 | 13 | 3 | 6 | 4 | 10 | 0 / 6 / 6 |
| 515 | 41 | 13 | 20 | 14 | 31 | 5 / 22 / 24 |
| 516 | 45 | 9 | 18 | 12 | 34 | 0 / 23 / 23 |
| 675 | 51 | 11 | 15 | 17 | 35 | 0 / 54 / 74 |
| 834 | 57 | 12 | 17 | 20 | 42 | 0 / 66 / 75 |

Oracle upper bound on consecutive-year same-month-coverage pairs with >=2 changed labels in BOTH directions: 0/0/0/24/27 with all exact labels, 0/0/0/15/24 if complete physical+acoustic sources only. Not independent pair samples or rarefied comparisons; no traits actually filled. With 834 or 675 as alternative Honduras version, total at most 27 rather than required 100. Consequently close current temporal design regardless of future trait completion. The coordinate-year representation is not a verified plot ID or effort equivalence. 

Honduras overlap: 2513 / 2892 coarse exact coordinate-date-species keys, 2510 common (99.8806% of 675, 86.7911% of 834), all 2510 counts equal, no duplicate rows within these keys. Strong evidence of overlapping data versions, not proof every event identical; no sum or deduplication across versions. Treat 834 as sensitivity alternative, not independent project.

Decision: do not chase additional traits to rescue V38/V39 temporal comparison. No biological negative conclusion from support gate. For separate horizontal empirical assemblage source, Toth et al. (2025), doi:10.1098/rspb.2024.1679, data doi:10.5061/dryad.zw3r228gw, source 90 published bat studies and 190 retained species according to paper; verify actual raw sample files and overlap, methods and trait coverage before designing independent test. No main merge.

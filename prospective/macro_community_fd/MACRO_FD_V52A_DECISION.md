# V52A decision — observation support STOP (2026-12-01 JST)

Contract a2716d54ae282440e9d6eb516fe17a9450b60dc6; implementation b015b8ff289140e4e9f2a5954c6ff042ee60bb89. Initial workflow c4c7e4b1d9719b253cbfecbf56be672e6d9ab84b (run 46541718621) failed before job creation; the pip command was an invalid YAML plain scalar. Only block-scalar formatting repaired in 9f3728421f8bdcf0f18133f57f5faba403e79c6d. Successful run [46541788583](https://github.com/zuizui0223/batter/actions/runs/46541788583), actual status OBSERVATION_SUPPORT_STOP. Artifact 15435404701, 3954 bytes; independently downloaded SHA256 04857f1565ecf59cf63ed92007ae5122be0e66e82413aca4afb45320819588d6 matches registry, ZIP CRC clean. Result member 37787 bytes SHA256 f532515f0a9d5c12aced6e345eaf03f037563e1a430d72747bb9310222ce8cc4.

Source GitHub commit 54e8897e91e541e598f01d54058fc4f0cfca6d83, fixed CSV 1903337 bytes, Git blob 01964c15d5ee9ed2fc6d8f7fc43c3465c85681e9, SHA256 0f474ab7248be5f6766aa2c62df6dd48434b9348e21744f716e04f56bf5b42e6. cp1252; expected 13 source columns, all 17285 rows parsed. No verification of byte-equivalence with Figshare. Raw source hash reported by runner; aggregate receipt independently verified. Attrition: 16717 exact-format binomials, 5139 records /43 species matching V34, 3505 known collection year and reference, 3494 valid coordinates, 3472 fixed Africa box, 544 known-year forest-mask records.

| Screen | Pre-dedup records | Matched labels | Species with matched labels | Per-species gate passes | After focal exclusion: passes |
|---|---:|---:|---:|---:|---:|
|2010–2024 primary|106|44|20|0|0|
|2010–2024 museum accession present|84|29|17|0|0|
|2000–2024 secondary|194|85|23|1|1|
|All known years secondary|544|197|31|5|4|

Primary cross-genus matched strata 11; after exclusion 9 (81 records, 32 matched labels, 15 species with matched labels). All global support screens fail. No matched ecological response, model or score. Temporal and source-match support, not just taxonomy, is limiting. Do not use older records, remove source matching, reduce spatial support, or select taxa to rescue V52A. The same observation-source limitations (unknown collection effort and behaviour, temporal mismatch with GEDI) preclude causal sensory or actual occupancy interpretation even if sufficient. Overlap with prior occurrence archives has not been checked. This independent compilation is not an established independent sample. Close the source and preserve all V50/V51/V52A stops. New ecological testing requires a distinct data source with actual height-resolved or standardized comparable observation coverage, rather than another opportunistic refit. No merge or submission.

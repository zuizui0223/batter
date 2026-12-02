# V59C decision — TABLE_CENSUS_COMPLETE, modern community source candidate

2026-12-02 JST. Contract b8464f6be1ed953d3a9f56d47183282378d7dd04; implementation 15de02b4e66820823f41cac92ac1b055b648d261; workflow d11a7141920b5fe6ad25f507732d17c9aba2b1c8; run 46790059040 success. Artifact 15560847349 (2344 bytes), locally independently downloaded ZIP SHA256 292bd5e903a09afe0681952cadb72b3f12cb834e45eacdee387db628d616379f, CRC clean; JSON SHA256 362703edcd433fad2a93eae834c23d1f3134c2775e96187293fd811fe52182bc. Exact public form bats, all geological checkboxes unchecked, four same-host explicit links HTTP200. Repaired HTML option default semantics verified, no further filter tuning. Raw source bytes acquired in runner but not retained or independently downloaded locally.

| source table | bytes | SHA256 | rows |
|---|---:|---|---:|
| register |895449|88c508ef7fe800c822ab6afbc3327c81e49b25ca3b82864df53b591cda8c19fc|4128|
| named species |52178|2c97605dc3f233302d3df0e1b17ee87285499daa22cab6b6f6bbce7ba70e076d|593|
| samples |68861|756328ff2a24a15ab2db7fe8abbb0300dfd9d8986ba57b1457dc0fa26870b73a|305|
| references |53263|746b0f5447835d23a6a898176bc6677375aba665e867d71afb22218ed5ffcb1a|204|

Register: 300 unique sample-no values, 207 unique ref-no values, 54 country labels; 4050 syntactically exact binomial rows / 589 distinct exact normalized binomial names; all 4128 counts numeric positive and habitat nonblank. Species table 589 exact binomials, not independently verified accepted taxa. Sample table 305 rows, 300 unique sample-no and 207 reference-no values, 304 nonblank sampling-method values (263 rows match fixed capture vocabulary, zero acoustic), all habitat nonblank. References table 204 unique ref IDs, 45 DOI fields nonblank. Differences in record/sample/ref counts require explicit key-integrity audit; no assumption of unique sites or independent studies. This export has contemporary habitat/alteration/protection/disturbance rather than V59B geological schema, but no explicit survey date/year, effort, positional precision, flight height or vertical layer. Reference publication year and database created date are not survey time. No direct GEDI join, no detection-corrected occupancy, no raw coordinates/site IDs/person metadata distributed. Overlap with previously analyzed community sources is unresolved.

Next: exact same export byte replay for a new source-support census only, not another filter query; verify the four hashes and stop on source drift. Count documented, consistent within-reference and within-method habitat contrasts before any ecological outcome analysis. Preserve V59B Holocene stop and earlier trait/SDM failures. No main merge/submission.

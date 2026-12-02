# V2a — completed file-night reconciliation
Frozen amendment d074a095805cfd4008a265f3e78bc8e932a2a60f; implementation c54968529398404c04cca980c6ac6ad64477a209; workflow f936d130cc1f04ff5b42d602d30a2dc9385d632b. Run 46855478193 success and internal COMPLETE. Artifact 15592570052 ZIP 121568 bytes, locally verified SHA256 08d0736997b0cdc24495b7a33b3ac5027d7ae510657a08fdb79c896033f53f92, CRC pass. receipt.json SHA256 76c62c44185e92f3d03c9483f6382d04962916a2e23f793150881daccf54f766; midn_file_nights.csv.gz b122a8a34ee3c94ea1c6139cc066bbd080d2b181e0e9949a4f48d259c772a206; midn_species_file_nights.csv.gz 9bf8d9b579554d6c865b32ce336affffa9a9dc491201a93ee58a4bff744e2349; glca_file_nights.csv.gz d341b34bd1942e5529509873cd4118827bc26675874cfd40ea37678a3baf00ff; glca_species_file_nights.csv.gz dac0e664f45183e8f40e495ca44ed99012ba860a81ca8b2d256bc25cedde4396. Independent local aggregation of actual archived CSV rows confirms all accepted-night/file/deployment/site counts, month totals, unique key and label-incidence bounds. Both source database hashes match V1 exactly.
| Metric | MIDN | GLCA |
|---|---:|---:|
| Stationary table metadata count | 2291972 | 79599 |
| CSV rows | 1560143 | 79599 |
| Unique exact file keys | 1560140 | 79599 |
| Files inside valid recorded interval | 1517410 | 78334 |
| Dated file-bearing deployment-nights (accepted) | 3949 | 186 |
| Accepted deployments | 68 | 61 |
| Accepted sites | 52 | 17 |
| Accepted point locations | 52 | 61 |
| Strict interior interval nights | 3823 | 128 |
| Forest-joined points | 12 | 0 |
| Forest-joined file-bearing nights | 1189 | 0 |
| Forest-joined 96km tiles | 3 | 0 |
| Exact classifier label taxa in accepted files | 0 | 18 |
| Exact classifier taxa matching 122-trait roster | 0 | 11 |
| Accepted files with exact auto species labels | 0 | 61783 |
| Accepted files with exact manual species labels | 0 | 0 |
CSV/JSON same selected-field digest and counts for MIDN stationary table (-731829 relative to catalog), GLCA tluSpecies (77 vs 76). Both readers share MDBTools engine; not independent database recovery. All ten metadata FK checks pass in both sources; no duplicate PK or orphan classifier rows in observed iterated export. UTM NAD83 conversion recovers 49 MIDN and 62 GLCA point coordinates; MIDN 2 valid explicit lat/lon; 2 invalid/outside, 39 nominal margin exclusion, 12 forest join. GLCA 27 nominal margin, 35 no qualifying forest tile. Source coordinates not assumed exact. MIDN AutoID 1,322,392 nonempty unmapped/nonbinomial, 237,751 empty; both manual fields completely empty. GLCA accepted species codes are not manually vetted. No implied zeros or known true recording effort. A file-bearing night is not necessarily a functioning detector for the entire night; declared intervals are not effort. Even if MIDN label mapping is resolved, the three forest tiles do not support a broad ecological test. No ecological model fitted.
Independent reader V3 design f4f2631404ed98abad14d94981fe928e7b856395, separate Jackcess/MDBTools code and workflow fa5459081010b13f481756a55a8dca0d8b395281, run 46856580833. Purpose: determine whether separate Access engine reproduces active row set and actual compact AutoID labels, not to force ecological fit. Main unchanged.

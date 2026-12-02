# V3 — Independent Access reader and final NPS support decision (2026-12-02 JST)

Design f4f2631404ed98abad14d94981fe928e7b856395, Java reader d548d0b1a8e70d481fb6ee0678d5adc9d3fb65b1, Python comparison 8bea10e9f900cf931eea9e38b0b21e3bfec5da8f, Maven pin 5b6ffd7ca361b738d1d75b78347354ada7a189fb, workflow fa5459081010b13f481756a55a8dca0d8b395281. Run 46856580833 completed successfully. Artifact 15592295395, ZIP 900 bytes, exact downloaded SHA256 a46022b95b66d9aca445b244df775fb59e993bb5b424e88b11f63f859c457ffb, CRC pass; receipt.json SHA256 dfc8f0dc1bb2823c79e1085bb8e534bd140586645eaaa580835acf43e703e21b. MIDN original 908894208 bytes and SHA256 c4331dbcb3d8a2e885325b17ea366bdbb30c91471f87a1b38afc2048b4901c00 reproduced.

## Independent reconciliation
Jackcess 4.0.11 and MDBTools independently iterate 1,560,143 stationary rows, each with unique nonempty primary IDs. Every selected tuple (normalized ID, deployment ID, AutoID, ManualIDSpp1/2) agrees by ID; neither engine has exclusive IDs or different selected fields. Lookup table 77 rows, identical selected multiset and 156 unambiguous mapped aliases. This supports the iterated active row set and classification columns, not all fields or the physical cause of the catalog count discrepancy (731,829 rows). No claim of deleted or corrupted rows. Original file and temporary selected rows deleted after audit.

| AutoID category | rows |
|---|---:|
| NOISE | 948114 |
| NOID | 98502 |
| empty | 237751 |
| other unmapped string, length 6 | 243410 |
| unmapped numeric strings | 32366 |
| exact matched species | 0 |
| total | 1560143 |

The label counts match between engines; both manual fields empty throughout. No species mapping was established for the unresolved 275776 rows. Their string shape alone cannot identify taxa. Manufacturer's documentation describes AUTO-ID as a file-level automatic classification, with separate noise/unknown labels and manual review; not every classification row represents a confirmed bat species. Source catalog https://catalog.data.gov/dataset/bat-acoustical-monitoring-data-from-virginia-national-park-units-2019 and manufacturer guide https://www.wildlifeacoustics.com/uploads/user-guides/Kaleidoscope-Pro-User-Guide08192025.pdf (documentation, not dataset-specific code crosswalk).

## Final support decision
Close this two-source effort/forest ecological test. V2a has 3949+186=4135 valid linked file-bearing deployment-night records and 1517410+78334=1595744 file keys within each deployment interval. They are neither independent survey nights nor verified full-night operation. MIDN forest-joined 1189 deployment-nights, 12 sites, only three 96km forest tiles, exact taxon roster unavailable. GLCA has 18 accepted auto-classifier taxa (11 exact trait matches), zero admitted forest tiles. No manual species labels; no actual vertical bat locations. Do not broaden coordinate tolerances, infer species from classifier string shape, impute operation/non-detection, or promote desert records into forest cohort. No ecological model was fitted. New broad macro analysis requires a source with contemporaneous, explicitly documented effort and region/vegetation coverage; original 12km macro DB remains available. No additional raw scans of these two sources in this frozen design. Main unchanged.

# Integrated vertical DB v10: bulk expansion (2026-12-21)

Append-only v9 extension. Preserve the 50-landscape default frame and 31 paired forests unchanged; new bulk records are separate observation types, not independent paired forests.

- African bat database (Monadjem et al. 2024, doi:10.1038/s41597-024-04170-7): pinned GitHub CSV, 17,285 records, 266 species, 56 source country labels. Voucher-based occurrence, not abundance.
- SEABCRU publisher on GBIF: complete snapshot of 26 registered datasets, 19,341 occurrence records (2026-12-21); original IDs, species labels, public coordinates, event metadata and license retained within projected snapshot. Per-dataset DOI and citation in manifest; CC BY-NC 4.0. Cave records, reference calls and specimens cannot be treated as captures or paired forest observations. No independence assumed relative to existing GBIF or literature records. Source records may overlap elsewhere. 
- ATLANTIC BATS (Muylaert et al., doi:10.1002/ecy.2007): 21,320 site × taxon cells, 205 sites, 104 source labels, 91,880 reported captures, 2,517 positive cells. Strata_sampling denotes protocol scope, not independent counts at each height. U=195 sites, UC=7, BC=1, C=1, unknown=1. 2020 workbook stored separately; no double counting. Reference ID bat2105 vs capture/site bat1205 left unresolved, not silently edited. Zeros are source matrix entries, not validated absences.
- AfroBaT (doi:10.6084/m9.figshare.23587260.v1): all 11 original pre-imputation tables, 320 species, raw ZIP hash same as v4. EltonTraits (doi:10.1890/13-1917.1): 1,116 bat rows from 18 historical bat families; diet and mass only; source full file hash matches v4. Source data are not necessarily independent of v9. 
- 1,306 literal name keys (not taxonomy-resolved species), 282 exact current v9 species keys matched with alerts excluded. 21 unknown guild keys have AfroBaT source rows; missing or multi-mode traits not promoted to definite guild. Join only exact names, not fuzzy or genus transfers beyond v9 registry.
- Frozen selected-column Asia snapshot and AfroBaT/Elton snapshots are checksum-verified. Pinned Africa and Atlantic files are re-downloaded with SHA256 checks. 
- Dryad individual payloads for Conenna, Sumatra and Bangladesh returned HTTP 401; DarkCideS and Gomes public download routes returned 403 or empty data. Not counted.
- Local fixture (v8 reduced + verified v9 species registry) passed 139 old table checks and 10 view comparisons; canonical v9→v10 replay is required for release. SQLite as Actions artifact only.

Run: bash prospective/vertical_db_integrated/v10/replay_v10.sh REPO WORKDIR

# v12 — Africa and Asia regional GBIF occurrence archive

Target live search counts (2026-12-21 JST): AFRICA 150143; ASIA 125985; total 276128. Filters: Chiroptera backbone key 734, coordinate present, no GBIF geospatial issue, present/detected. Actual frozen count may differ. These are source records, not abundance or independent forests.

The workflow requests an official DOI-bearing SIMPLE_CSV archive using configured GBIF username/password secrets, retains public metadata and source ZIP as an artifact, then rebuilds v11 and appends the v12 tables. To replay, supply the exact previously returned download key (predicate must match). The full archive must succeed and pass integrity/canonical frame checks before release.

## Tested sample (not the regional census)

16 countries, first 300 records per country; 4800 real API rows, 31 datasets, 299 exact extant MDD species, 2014 strictly screened candidate records (180 species). This is not random and does not have a DOI. The embedded ZIP is a compact subset of returned fields. Not part of the full canonical census; do not combine with it. Rebuild the fixture from a v11 database:
```bash
mkdir -p sample_raw
cat sample_snapshot/part_* | base64 --decode > sample_raw/occurrence.zip
cp sample_receipt.json sample_raw/receipt.json
python build_v12.py /path/to/integrated_v11.sqlite sample_v12.sqlite sample_raw --sample
```
The local test used the reduced v11 fixture, which does not have the canonical vertical view. The full Actions run requires 3491 canonical rows, 50 landscapes and 31 Tier A forests.

The strict candidate view excludes known GBIF-ID overlaps with v10/v11, possible African duplicates (name, rounded 0.01 degree lat/lon, year), non-exact or flagged taxa, unreported or >10 km uncertainty, missing license/country, and non-species ranks. This is conservative, not a proof of independence. Records retained in the raw source table. No claimed changes to paired forest count, no vertical-layer measurements and no promotion of occurrences into captures. No sampling effort or SDM evaluation is implied.

GBIF API docs: https://techdocs.gbif.org/en/data-use/api-downloads ; cite the resulting download DOI for full-archive use.

## Public API fallback (separate, no DOI)

The initial official-download job could not see username/password secrets. The fallback queries all pages for the 16 selected countries (initial total 142,121 records), using four bounded workers, page hashes, count checks and uniqueness checks. It saves per-country checkpoints during acquisition and requires the canonical v11 replay before producing a separate API snapshot database. It cannot substitute for the DOI-bearing entire-continent archive; do not count it in addition to an eventual official archive. The full official download workflow is now manually triggered when credentials are available.

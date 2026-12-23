# v28 target-source acquisition audit, 2026-12-24
Base v27: 217 registered locations; 31 independent Tier A landscapes; 10 quantitative vertical registry sites (3 strict). No change to these counts in this audit. The published 180 target points are not acquired observations.

## BDFFP — Yoh et al. (2022)
- Source DOI 10.5061/dryad.0vt4b8h2d, publication DOI 10.1371/journal.pone.0274637.
- Dryad landing page explicitly requires login for downloads. Current version lists Auto_UC_orginial.csv (28.96 MB, original spelling), Auto_UC_species_clean.csv (80.24 KB), README.md and README.txt. Companion Zenodo 10.5281/zenodo.6661542 previously audited as code only; no public data mirror identified in renewed search.
- Source README lists Season, Location, Transect, Distance, Habitat, Species, No. Physical point key Location×Transect×Distance, season is revisit. Preserve sonotypes. Do not treat presence-only event data as explicit zero activity.
- Study design: 164 points in 4 transects across 2 independent locations; U/C simultaneous; nominal 12 h/night × 3 nights, two seasons. Paper reports 11,808 hours, whereas 164 points × 2 strata × 2 seasons × 36 h would equal 23,616 detector-hours. Clarify whether reporting paired hours or a subset/other effort definition; do not use the nominal arithmetic as realized detector effort.
- Obtain raw ZIP and reconcile classifier inclusion set (article describes 12 retained units; README lists 16 codes), duplicates, missing visits, explicit zero cells, effort logs and preexisting BDFFP records before promotion.

## Thayatal — Plank et al. (2012)
- Thesis DOI 10.25365/thesis.13306; paper DOI 10.1111/j.1469-7998.2011.00859.x.
- Thesis: 16 sites, 48 paired survey nights, 2,170 call sequences, published site coordinates in Annex I; no site×taxon×stratum count matrix in annex.
- New acquisition lead: KFFÖ commissioned inventory final report, Hüttmeir & Reiter (2010), methods p.9 confirms 16 plots included, 3 repeat periods, paired ground and canopy detectors. Report species maps mark paired Canopy stations as one station, not each detector layer; cannot reconstruct counts or non-detections.
- Report: https://www.parcs.at/npt/pdf_public/2014/29964_20140722_174735_HttmeirU.ReiterG.2010-FledermuseimNationalparkThayatal.KFFEndbericht.pdf
- Public institutional contact https://www.fledermausschutz.at/kontakt (info@fledermausschutz.at). Request template below; not sent.

## Audit implementation
`python audit_vertical_sources.py --bdffp /path/to/Auto_UC_species_clean.csv --output audit.json`
or `--thayatal /path/to/normalized_export.csv` (requires explicit documented mapping).
Tests are synthetic schema/logic checks, not source observations. Audit reports matched native cells and sites; gives no formal promotion without effort and lineage reconciliation. No data are fabricated.

## Data request draft (unsent)
Dear KFFÖ team,

I am working on a comparative ecological study of vertical habitat use by forest bats. I would like to ask whether the batcorder data collected at the 16 paired ground/canopy sites in Thayatal in 2010, described by Plank, Fiedler & Reiter (2012; DOI 10.1111/j.1469-7998.2011.00859.x), are available for research reuse.

Ideally, I would need the site IDs (coordinates if shareable), survey dates or periods, detector strata and heights, recording effort and interruptions, and call sequence counts per species or acoustic taxon, including confirmed zero observations. Available vegetation measurements and taxonomy documentation would also be very helpful. A site-by-night-by-stratum table is sufficient; original sound files are not required. I would cite the original study and dataset and respect any usage and redistribution conditions.

Could you please advise whether the data are held by KFFÖ or whether I should contact the original authors?

Best regards,
Ruiqi Zhang

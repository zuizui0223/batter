# Vertical functional diversity SDM (FD1–FD7)

Archive of the 2026-12-04 JST project analyses. This is an assumption-conditional map and held-capture forecasting study, **not a validated global 3D SDM**. Upstream B17 and its gates remain unchanged. Each stage contains the original source scripts, protocol (where present), compact outputs and original package manifest. See ARCHIVE_MANIFEST.json for exact source-file hashes and full-package ZIP SHA256/CRC receipts. Larger cell/prediction arrays, raster maps, logs and full ZIPs are not committed in this text snapshot; they are retained in the separately delivered conversation packages. Original source archives and range masks are not redistributed. Some scripts depend on prior stage derived outputs and original archives; obtain the original packages or rerun prior stages as specified in the stage READMEs. The original per-stage README status statements about GitHub refer to the time of execution, not this later archive commit.

| Stage | Main result | Status |
|---|---|---|
| FD1 | Rao Q within/between height partition; 4 analytical + 200 randomized tests | numerical core |
| FD2 | 245 species, 4,537 coarse cells with >=5 taxa; 16 relative height bins | scenario atlas |
| FD3 | Absolute height and foliage sensitivity; geometry dominates modeled local density increment | scenario only |
| FD4 | Fixed flight-trait model reduces conditional recorded-layer beta-FD error, 10 forests; external rank prediction weak | partial diagnostic, gate failed |
| FD5 | Direct community prediction with coarse forest structure does not outperform fixed species model | gate failed |
| FD6 | Horizontal roster prediction improves in South America but not beta-FD; European environmental record-label model fails prevalence baseline | both gates failed |
| FD7 | Joint trait model improves recorded species-layer likelihood; structure interactions fail transfer and within-species change prediction | gate failed |

Next: FD8 observation-process separation. Prioritize independently documented sampling height, effort, matched location and species-level detection information; do not fit more structural terms to the same sparse capture panels. Separate true height allocation from capture/detection and distinguish geographic species-pool support from local occupancy. No promotion of P4 or FD7, no causal forest response or inference above RH98.

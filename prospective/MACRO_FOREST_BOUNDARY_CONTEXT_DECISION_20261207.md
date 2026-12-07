# Native forest-boundary context — decision (2026-12-07 JST)

Completed [run 47808052702](https://github.com/zuizui0223/batter/actions/runs/47808052702), implementation head bb0d155f1465e5cdedb677f22dccfe7ed49f5b48, [artifact 16054567733](https://github.com/zuizui0223/batter/actions/runs/47808052702/artifacts/16054567733). Protocol 2af8b3aff488217381abfb1bbda478eab5daa000 before extraction/scores. Four old input ZIP hashes verified. Same previously inspected pilot and pairs, no new biological field data. This endpoint is conditional horizontal recorded-species-label sorting, not vertical use, occupancy, abundance, or connectivity.

## Actual native raster acquisition

ESA WorldCover 10m 2021 v200 public COG, 52 tiles read out of 52, 1604 tile-cell parts; 1587/1587 original eligible cells passed the full class fraction and area readback. Max absolute class fraction error 1.90265858623917e-12; max relative area error 5.349267263188273e-12. Native center-assigned pixels stitched across seams before edge counts; four-neighbour contact inside cells, actual WGS84 side lengths, valid area denominator. Synthetic edge and seam tests passed. No coordinates, provider IDs, raster arrays or raw occurrences released. Admitted pixel hash a3afcf879077187f543867bbf3e5a3fbbd19c27323e59d3299c91f6435726330. Raster geometry is map-class adjacency, not direct local canopy clearance. Counts exclude interfaces crossing the 1-km cell perimeter by design.

| Measure | Nonzero cells | Maximum m/km² |
|---|---:|---:|
| Tree–water/wetland | 631 | 7000.913 |
| Tree–permanent water | 613 | 6527.355 |
| Tree–herbaceous wetland | 78 | 3263.336 |
| Tree–terrestrial open class | 1586 | 21828.616 |
| Tree–all other valid classes | 1587 | 36228.603 |

Full original support preserved: 28284 spatial comparisons, 20327 strict comparisons, 44 strict blocks, 14 taxa, 13 strict intersections; 38 strict blocks contain positive wet edge. Original B and S reproduced within 1e-7. Both primary gate tests failed despite full source support.

## Forecast scores (negative cross entropy; higher better)

| Model | Spatial | Strict source + geography |
|---|---:|---:|
| B adjusted baseline | -.639305507 | -.625884141 |
| S baseline+R50+PAVD | -.626081260 | -.626736606 |
| A S+wet/open areas | -.631435190 | -.635219445 |
| E A+wet/open edge lengths | -.654990534 | -.662706705 |
| C A+two squared area terms | -.631123799 | -.636213194 |
| I E+two edge×PAVD interactions | -.658638103 | -.666228960 |

Strict E-A gain -.027487260 (16/44 positive blocks, 3/13 intersections), conditional block bootstrap [-.066347575,-.002745978]; delete-one range [-.028932919,-.012093320]. E-C -.026493511 (18/44, 4/13), interval [-.064296327,-.002338229]; all delete-one means negative. Spatial E-A -.023555344 (21/48, 1/5); E-C -.023866735 (21/48,0/5), intervals negative. I-E -.003522255 strict, -.003647569 spatial. Conditional resampling intervals not population inference. Score gain is not a biological causal estimate. No drop-one edge diagnostic performed, per protocol primary gate failed.

## Decision
NATIVE_HORIZONTAL_BOUNDARY_SUPPORT_COMPLETE / PREDICTIVE_GATE_FAIL. The previous water-area failure cannot be rescued by these measured horizontal contact lengths; performance is worse even against equal-flexibility area model and removing any one strict block. Do not continue tuning edge definitions, grains, transformations, or thresholds on this inspected archive; do not claim no ecological edge effect. Local water-margin vs gap associations use a different response and scale. Pixel contact lengths do not measure whether a bat can enter the neighbouring space, horizontal corridors, or where a gap is in height. Retain geometry table as a validated landscape covariate archive, not a validated 3D habitat surface. No change to previous geographic SDM. Next distinguish vertically explicit gap/clearance measures from horizontal map classes using independent aligned height×activity×effort data; if unavailable, integrate the current evidence and stop proxy iteration.
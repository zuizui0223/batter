# How two mapped strategy fractions vary with distance from the equator

These post hoc slopes describe the two reported joint categories that accounted for much of the previous prediction gain. The response is the untransformed fraction in the original V32 cell map. A cell's contribution to a category is calculated from the potential species assemblage and the recorded coarse diet shares within each species' reported stratum. Differences are arithmetic differences of percentage points. No calibration, projection, clipping, or log-ratio transform is used. The 12 fractions sum to one within floating-point precision. An increase in a fraction can accompany a decrease in another by construction.

In each named region and cohort, regress the fraction (in percent) on absolute latitude divided by 10. Each occupied native block gets equal total weight, shared equally among its cells. A slope of +10 means that the fitted fraction is 10 percentage points higher for a cell ten degrees farther from the equator within this regional support. The linear description uses the available range of latitudes. Each region includes one of the V32 boxes, and Africa and South America span both hemispheres. The analysis pools both sides of the equator in these two regions. It summarizes mapped potential assemblages and cannot identify a climate effect, the prevalence of local foraging behaviors, or the reasons for the gradient.

## Direction and magnitude

Values below are slopes of aerial–invertebrate share minus arboreal–plant share in percentage points per ten degrees of absolute latitude. The two block sizes are alternative weights for the same cell values.

| Region | 234 species, 5×5 | 234 species, 10×10 | 1,034 species, 5×5 | 1,034 species, 10×10 |
|---|---:|---:|---:|---:|
| Africa | 12.19 | 11.28 | 10.09 | 10.44 |
| Australasia | 34.60 | 34.40 | 22.64 | 28.90 |
| East Asia | 13.22 | 13.36 | 11.15 | 11.29 |
| Europe | 3.36 | 1.69 | −2.08 | −2.87 |
| North America | 18.99 | 17.87 | 19.17 | 18.70 |
| South America | 19.59 | 19.78 | 22.24 | 22.65 |

In the five regions other than Europe, aerial–invertebrate fractions rose with absolute latitude, and arboreal–plant fractions fell, for both rosters and both block sizes. In Europe, the aerial–invertebrate slope was +2.79/+1.00 in the 234-species map and −2.67/−3.43 in the broader map. The corresponding arboreal–plant slopes were −0.57/−0.69 and −0.59/−0.56. The latter category had a positive value in only one of the 388 European cells in the broader map.

Each of the 24 regional, roster and grain estimates of the two-category contrast retains its full-map sign after omitting any single native block from that estimate. The accompanying deletion ranges express finite-map influence. They do not quantify uncertainty in species ranges or trait assignments.

## Matched spatial support

The cohorts have 6,227 common region–cell keys. Limiting both sets of proportions to the same cells produced positive contrast slopes in the same five regions at both block sizes. On matched European cells, the two rosters also agree, here on a negative slope. All 388 cells in the European broad map occur in the 779-cell primary map. The common cells extend from 35.1° to 50.6°N. The full European primary map extends to 62.9°N. With the primary roster held fixed, limiting cells to the common set changes its slope from +3.36/+1.69 to −4.34/−5.10. The broader roster gives −2.08/−2.87 on those same cells. This isolates a sufficient explanation for the sign difference in the original comparison: changing the spatial support changes the sign within the primary data. Other differences between rosters can still affect magnitudes.

## Reproduction

The complete tables give category-specific slopes, descriptive means, geographic support and the full range over one-block omissions. The script verifies each slope using both the block-moment calculation and direct weighted least squares. Run the following command with the two archived V32 cell arrays in the indicated paths.

```sh
python strategy_latitude_slopes.py primary_cells.npz broad_cells.npz strategy_latitude_slopes.csv --matched-output strategy_latitude_common_cells.csv
```

# v22 — forest-first extension (2026-12-23)

Base: v21, commit 072ba6d6c643265e0995a0469589720a1603fad8, successful Actions run 51244529282. This is append-only: 237 previous tables are schema- and row-hash-verified. Six new tables. Rebuild with build_v22.py BASE.sqlite OUT.sqlite, then verify_v22.py BASE.sqlite OUT.sqlite.

## New primary observations

- Limousin, France, Barataud & Giosa 2020, [report](https://gmhl.asso.fr/wp-content/uploads/2023/06/GMHL_2020_Stratification-verticale-activite-chiropteres-forestiers.pdf), Table 7: 19 species × 2 layers, exclusive weighted acoustic contact percentages. Equal simultaneous ground/canopy listening, 44 sites pooled, 660 h 10 min. Count this as ONE pooled region, not 44 independent forest panels. Table 7 rounding is retained (one sum 100.1%). No raw counts reconstructed. The study's regional result is not a site-level community composition profile.
- Tanjung Puting, Indonesia, [Struebig et al. 2006](https://doi.org/10.1017/S0030605306001190), methods and Results p450: four ground mist-net species (9 captures), one canopy mist-net species (1 capture); 16 and 42 net hours, respectively, different nightly coverage and opportunistic placement. Zeros refer only to the exhaustive reported mist-net catch, not absence from a forest. Exclude all harp-trap catches. Sparse auxiliary only, not Tier A or scored rank validation. Sebangau was harp-only.

## Additional rank-specific diagnostic

Eight landscapes, 12 site panels, seven study blocks, 205 species-site observations (some historical or previously analyzed): Limousin (new), Iwokrama, BCI, Kuala Lompat, Sepilok, Yurubi, SC pine, Redwood CA (five nested sites). The latter seven landscapes were already present as auxiliary data in the v9 frame, not new discoveries. Exact counts with unknown common relative effort, within-species layer proportions, mean rates and within-layer composition percentages may support pairwise ordering: for two layers, common multiplicative effort or community-total scaling leaves rank invariant. Species-specific sampling bias, unequal time coverage, mixed methods and rounded proportions are not corrected by this fact. Never combine these as count targets or use them to estimate absolute vertical spacing. Retain source study blocks and prior exposure; this is retrospective diagnostic, not blind independent validation. No A promotion; exclude Afi (count discrepancy), multibin unknown efforts, interval-only panels, Tanjung sparse.

History-only prediction uses other A landscapes' two-layer effort-adjusted upper-share averaged by landscape and species within method. Digit D3/D5 diagnostic uses v21 audit-safe ratio; scores larger ratio as higher, with no fitted coefficient. Exclude pairs with overlapping rounding bounds (for rates/proportions approximate source precision); score ties in prediction half credit. Report per site, no inference from pair counts (dependent). History vs digit coverage differs, so not a head-to-head model comparison; no claim of improvement. Limousin history 15 taxa, 104 comparable pairs, 64.9% tie-half concordance. Its digit coverage is only two taxa. Redwood sites share one source; no pooled inference.

## Bulk external synthesis intake

Source: https://github.com/schefferslab/Vert-Strata-Meta/tree/master/data/stripped_data/curation
- sites.csv blob 92004cec07440762aa1182d9d5453a74f0388dd3; filtered rows with taxa Bats, 26 source site records, 22 studies.
- plots.csv blob e045c28885fde7cab99594bc4a6abfd259c27d87; corresponding studies, 88 layer metric rows across matching links.
- These are published community-level aggregate metrics, not species-level capture matrices; source/site overlaps with existing DB are expected. Not counted as new independent forests. Use for candidate reconciliation and separately designed total abundance/richness diagnostics.

## Next highest-leverage target
Guadeloupe Gervain & Jourdan 2025, 9/10 forest sites candidate: Table 9 is site-by-stratum presence but not available as extractable text in current retrieval; do not guess from adjacent prose. https://www.plume-de-naturalistes.fr/wp-content/uploads/2025/01/03_GERVAINJOURDAN_2025-01_Chiropteres-entomofaune-canopee-sous-bois-tropical_Plume9_105-198.pdf
Recover site-layer matrices for Limousin's 44 sites and Guadeloupe, and original net data from African/Asian candidates rather than treating pooled reports as multiple forests. No new Tier A count landscape in this release.

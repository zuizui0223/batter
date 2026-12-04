# FD30 — new external candidate, partial identification from published margins

Frozen protocol 640b0ec8e213dd252192a78d134c82370779aeca. Run [47324343084](https://github.com/zuizui0223/batter/actions/runs/47324343084) succeeded; [artifact 15836782199](https://github.com/zuizui0223/batter/actions/runs/47324343084/artifacts/15836782199), digest sha256:2d6090adeeaef4994e66168fec67d9afc6bc1abd2ab11f3bcc4a2715a570324e (Actions metadata). No new model fitting or independent observed q calibration. Main unchanged.

## Source and audit
Duco et al. (2023), [DOI](https://doi.org/10.53562/ajcb.75868), [publisher PDF](https://ajcb.in/journals/full_papers_dec_2023/AJCB-Vol12-No2-75868_Duco%20et%20al.pdf). Seven sites, ten species, 15,332 capture events. Candidate different named sampling landscapes and period from Makiling/Palanan; full prior-archive independence not certified. Table 2 and Table 4 margins agree exactly. Source PDF retrieved, SHA256 5fcca4a05a512e2a89dd04f936d525c466ed2c44c1932e548d47f68667519276. Layout text checker matched 9/10 species rows and found all four height totals, not positional Table 4 verification. The remaining Rousettus amplexicaudatus row was separately verified against the publisher PDF's parsed Table 2 (printed p.307): 349,231,1789,2997. Automated row-check status is preserved, no automatic source promotion. PDF screenshot retrieval unavailable; no claim of visual verification. No original source observations redistributed. Exact wing archive and CSV hashes verified. Exact-name wing overlap four taxa in both habitats (2648/5533 and 4936/9799 captures). No acoustic or integrated FD calibration.

## Marginal constraints and feasible witnesses

| Habitat | Captures | Upper | Lower species | Upper species | Feasible presence patterns | Distinct vertices |
|---|---:|---:|---:|---:|---:|---:|
| Forest fragments | 5533 | 3797 | 7 | 10 | 112 | 7168 |
| Reforestation | 9799 | 4187 | 7 | 8 | 1 | 80 |

For fixed weights and negative-type dissimilarity, Rao between-layer fraction is convex in unknown species-level upper counts, using the quadratic-over-linear representation. Maximum over the specified marginal-constraint polytope is at an integral vertex; all feasible presence patterns and vertices enumerated, every witness checked for integer totals and richness. Safe lower bound is zero, not necessarily attainable; reported low witness is feasible, not certified minimum. Other published site-level rate statistics and unreported raw counts may narrow these outer bounds. These are NOT confidence intervals or estimated observed FD.

| Domain / weights | Fragment feasible low | Fragment exact max | Reforestation feasible low | Reforestation exact max |
|---|---:|---:|---:|---:|
| Taxonomic / captures | 0.000001863 | 0.400090 | 0.00000004856 | 0.506297 |
| Taxonomic / equal species | 0.013790 | 0.094067 | 0.020817 | 0.120628 |
| Wing / captures | 0.000007324 | 0.679513 | 0.000001641 | 0.645365 |
| Wing / equal species | 0.000115 | 0.545983 | 0.173554 | 0.685917 |

Both directions of habitat ordering have constructive feasible witnesses in all four comparisons, including the exact same four-species wing roster. Cannot identify even the sign of the habitat difference in vertical FD from these margins alone. Capture rates pooled by effort give upper/lower 10.065 and 2.934, distinct from paper's mean sampling-unit ratios (roughly six and two). No inference of ecological density or causal disturbance response.

## Decision
Direct species-height validation gate remains closed. FD30 is a quantitative identification-limit check, not a negative ecological result. No q recalibration, no empirical validation claimed. Prior FD19/21/26–29 conditional conclusions unaffected. Next admissible source needs observed species×height counts and preferably site-specific effort, repeated samples and source-independent detection metadata; do not substitute another modeled allocation or use marginal sums as reconstructed observations.

# FG6 numerical and cache replay review

**PASS.** Reconstructed all1,463 primary coefficient evaluations without importing a fitting implementation or calling an optimizer. The original new species response was independently recovered from the pinned B54/B58F input joins; all63×6 old response values remain exactly unchanged.

## Fit provenance

- New physical fits: **1,067**.
- Reused FG5 logical evaluations: **342**, drawn from138 distinct saved FG5 fits.
- Reused earlier FG6 logical evaluations: **54**.
- Primary coefficient replays: **1,463**.
- Reference coefficient replays: **1,121** logical evaluations, including all1,067 new physical fits.
- Historical FG5 reference coefficients unavailable: **342** logical evaluations. Their archived numerical certificates and unchanged donor diagnostics were checked; unavailable coefficients were not reconstructed or invented.

Every declared reuse has exact full-matrix/response/ordered-key/version identity, exact inherited parameters and unchanged reported held predictions. Training means/SDs and constant-column selection independently agree exactly.

## Numerical replay

| Quantity | Maximum or minimum | Frozen bound |
|---|---:|---:|
| Primary gradient infinity norm | 9.72420302176e-11 | ≤1e-10 |
| Available reference gradient infinity norm | 4.36416646091e-09 | ≤1e-8 |
| Primary objective replay error | 5.55111512313e-17 | <1e-12 |
| Held probability replay error | 2.22044604925e-16 | <1e-12 |
| Available primary/reference objective difference | 6.10622663544e-16 | ≤1e-10 |
| Available primary/reference probability difference | 1.28482570139e-07 | ≤1e-6 |
| Available primary/reference coefficient difference | 8.09681451122e-08 | ≤1e-6 |
| Minimum primary Hessian eigenvalue | 0.0127620744882 | reported diagnostic |

All reference status flags, including precision-loss states, are retained in the JSON census. Numeric certification does not mean the reference optimizer returned a success flag. This replay validates the saved numerical calculations and provenance, not an ecological causal interpretation.

Executed scorer SHA256: `6a21c786060df6fb81d8377510001c6e2f06cdc101c939c0fab41216782e835c`. Protocol commit: `e1ffed29c0fbe21ce1c5d96bb1d7e156a9894dd9`. Full row-level values are in `numerical_reconstruction.csv`; all pinned input and review-code hashes are in `NUMERICAL_REVIEW.json`.

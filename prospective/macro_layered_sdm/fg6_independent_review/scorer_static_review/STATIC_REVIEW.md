# FG6 independent static scorer review

**PASS: no blocking defect found.** The review read the full source and the fixed arm design, compared the response decoding and helper semantics with FG4/FG5, and parsed Python syntax with AST only. It did not import or execute the scorer or read a new response for this review.

The reviewed source before parent pin insertion was SHA256 `bc29a2d2ad1f8fce879fff8f9a0aaff1d9547f4a95c07fe2547bb48556c7b1b9`. The committed version differs only in the three planned protocol/archive pin literals. The exact committed hash and normalized comparison are in STATIC_REVIEW.json; commit 02b065f3d423ca3620bb484e2acc0bdd521aae73.

## Checked

1. Cache admission includes the model, features, solver versions, penalty, ordered areas and train/held roles, and complete predictor/response bytes. Exact array equality is checked again on reuse. Saved scaling, coefficients, objective, gradient and held predictions are replayed; prior provenance is retained. No FG5 fitting function is called to regenerate the baseline.
2. New mapped responses use the same packed-bit convention and parent-cell indices as FG4. Unique parent IDs, area counts, taxon key, array dimensions and bounded fractions are checked. The new species is decoded only after the committed protocol and input gates; audit-only never calls the response routine.
3. D common six is the six-species subset of actual D predictions and keeps the seven-species predictor pools. It is not another six-species fit. Guild aggregation averages areas within species-folds, then species, then folds, including the 3-versus-4 species imbalance.
4. Every arm retains all seven models and six fixed contrasts. MSE and stable finite-eta cross-entropy are reconstructed from saved predictions. The four-step decomposition uses absolute gain units and checks both its telescoping identity and changes in the underlying own/opposing MSE.
5. The primary arm stays expanded7; all other arms remain controls. Within-guild and separately signed between-guild flags preserve the fixed mean, fold-count and leave-one-fold conditions. The FG5 Newton and BFGS implementations and tolerances are unchanged.

Source eligibility and resource construction are responsibilities of the independently audited, hash-frozen input archive; the runner additionally validates its exact design rectangle and source-count metadata. Static review does not certify runtime results. Cached FG5 reference coefficients remain unavailable and are reported as such. A failing runtime certificate halts rather than selecting another model or deleting a fold.

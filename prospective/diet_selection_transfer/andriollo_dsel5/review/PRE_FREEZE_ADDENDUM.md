# DSEL5 pre-freeze update

This addendum records the root's later pre-score decisions and supersedes the corresponding tentative recommendations in `PRE_SCORE_METHOD_REVIEW.md`. The original review is retained unchanged as a timestamped decision record. No DSEL5 score or centroid has been computed by this reviewer.

## Accepted dictionary policy

The primary endpoint uses known family-name keys, with original Class/Order retained as provenance. Unknown families are qualified by Class/Order. This avoids artificial separation of the same known family such as Sminthuridae solely because the source taxonomies use different higher ranks. The exact unknown-key spelling must be fixed in the protocol/config before independent execution.

The source-only inventory subsequently identified 15 exact shared identification labels with different family assignments: 11 Pyralidae/Crambidae cases, three Pollenia labels assigned to Calliphoridae/Polleniidae, and Diurnea fagella assigned to Chimabachidae/Lypusidae. A fixed sensitivity coarsens each of those three paired family groups on both sides. It does not globally rename Pyralidae to Crambidae or infer every label's current accepted family. Original assignments remain auditable.

## Declared settings

The root will freeze nine settings: primary; epsilon 0.01; epsilon 0.05; order level; the three paired family groups in one coarsening sensitivity; exclusion of the five exact blank-overlap labels on both sides; source taxon union within a German colony-round; Swiss author-labelled Summer+Autumn; and 132 smaller pooled target replicas aggregated to 22 colony-round contexts. The latter must use the same 22 primary pooled contexts for its paired representation benchmark. A global 75-context mean cannot stand in for that matched benchmark.

The blank-overlap setting is diagnostic and does not prove contamination. The source-union setting does not emulate PCR or physical pooling. Replica samples contribute to a colony-round profile and are not 132 independent biological replicates. All settings must retain the primary frozen comparison and report any declared support change.

## Independent primary check selected before scores

The check specimen is `TA31-03`, Collex, Plecotus austriacus, sampling round A. It was selected as the lexicographically first eligible pooled target sample, using metadata only. The reviewer will reconstruct its full observed and predicted vectors for the fixed four models, all 75 primary context losses, the hierarchical target weights, and source/target memberships after receiving the root's immutable protocol/config commit.

Execution remains blocked until that commit is supplied. The main analysis implementation will not be imported or read for the reconstruction. Comparison to main outputs occurs only after the independent source computation is preserved.

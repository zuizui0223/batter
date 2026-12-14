# DSEL3 independent source reconstruction

Status: PASS. Independent reconstruction and comparison with the main implementation's outputs are complete. No unresolved implementation defect was found in the reviewed scope.

Frozen specification: commit `6485af0fb5e4190126170d02c3a152dee4b4dade`. The inspected PROTOCOL.md and config.json agree on primary definitions and the nine one-factor sensitivity settings. No protocol correction was needed.

`independent_review.py` reads the source CSV/TSV files directly using csv and numpy. It does not import, read, or execute the main analysis implementation. Its receipt records source/config/protocol/code hashes and package versions.

## Reconstructed prediction fold

- Target: FL round 5; training: FL rounds 2, 3, 4.
- Endpoint: family, EP-only, mean raw category detections then closure; complete six-bin night traps, epsilon 0.02.
- Categories: 335 fixed Class|Order|Family keys, including the two Asaphes species in the unassigned-family category.
- Models: U, A, D, H, L, M, S, S0, P.
- P uses only BE and NP rounds 2, 3, 4, with equal colony weighting.
- Saved: 3,015 model/category predictions with their held response; 9 H2/TV score rows; 335 parameter rows; independently reconstructed profiles for all 17 eligible primary contexts.
- Maximum probability-sum error: 3.33e-16.

## Time isolation and common-site support

All eight primary folds use strictly earlier rounds for within-colony training and for P. Primary support excludes only BE7, whose 04–06 bin is absent. All primary resource sites have six selected bins, and absent site/bins are never replaced with zero catches.

| Target | Common sites across all training and target rounds |
|---|---|
| BE5 | NG |
| BE6 | NG |
| FL5 | BF |
| FL6 | BF |
| FL7 | None; fold cannot be evaluated under this sensitivity |
| NP5 | FH |
| NP6 | FH |
| NP7 | FH |

Thus primary support has eight future contexts and the common-physical-site sensitivity has seven. Exact source sample IDs, per-round site sets, and all fold memberships are in independent_receipt.json.

## Comparison with executed main implementation

Executed main code SHA256: `384d69308eb0256b8578b246a2e2563f5dbd43b71d021c7f19c8fab76ae92cf7`.

`compare_outputs.py` reads saved outputs and independently reconstructed values; it does not import the main implementation. The common-site resource check also rereads the original taxon-detection CSV, so it verifies changed resource averages, not only reported site labels.

| Check | Compared values or rows | Maximum absolute difference |
|---|---:|---:|
| FL5 probability predictions, all 9 models | 3,015 | 0 |
| FL5 observed responses | 3,015 | 0 |
| FL5 H2 scores | 9 | 1.11e-16 |
| FL5 TV scores | 9 | 0 |
| All primary-context diet profiles | 5,695 | 0 |
| All primary-context resource profiles | 5,695 | 0 |
| Common-site training resource profiles | 8,710 | 0 |
| Common-site target resource profiles | 2,345 | 0 |

Exact guano and trap sample memberships, EP counts, and complete-site sets matched across all 18 candidate primary contexts, including excluded BE7. Eight primary fold memberships matched the independent expectation. All 80 evaluated setting/fold combinations and all 909 saved training memberships were strictly earlier than their target round; fixed-early/late training stayed within rounds 2–4. All seven common-site fold intersections matched; FL7 was excluded with `empty_site_intersection_across_unchanged_train_and_test_rounds`.

Machine-readable checks are in comparison_checks.json. These checks resolve the specified implementation risks; no extra model fitting or optional parameter search was performed.

This is an implementation and source-join check. It is not ecological independent replication, does not increase the number of colonies, and is not an additional exploratory model search.

# DSEL6 independent method and numerical review

**Status: PASS for the complete primary accounting.** The independent reconstruction and the main output agree within absolute tolerance `1e-12`. The maximum primary comparison difference is `5.551115123125783e-17`.

This is a review of post hoc decomposition of saved DSEL5 losses. It provides no new model fitting, significance test, prospective prediction, or causal evidence. Independent reimplementation covers the primary setting only. The main implementation separately reports its own identity checks for all nine saved settings.

## 1. Specification and independence

The frozen DSEL6 specification is commit `51c520abc19e7ca01365a724dcaeda8c46caa473`; saved DSEL5 results come from commit `8b5d39e7b61980b9ffbced548cd8015c5bb239f9`.

| Object | SHA256 |
|---|---|
| Frozen PROTOCOL.md | `57d70dc48473902ddf219fc8e7ab7d0fad48dcd9ba0278d279c76e7325edc493` |
| Frozen config.json | `902e5122e9f205421a7c69d3d4486d77be1fcd2d35c5c3e14d2de555f0d223e2` |
| Independently executed reconstruction | `14ddd3b82ec170e87b92151f37d4797d3d35f3b2cce782bad22e9b48c21eceef` |
| Executed comparison | `3a774b5b9b65e5ea9420e47a7bfc94886eada3d6b2a633b03e84efefeab47ff2` |
| Main executed code, identified by its receipt | `b3a2c7c5e28c18552ce1659cd237ae0792d8946b23eccf95abaee262d1950315` |

The independent reconstruction verified all 13 input hashes and byte counts, assembled its arrays from the pinned DSEL5 outputs, and saved its vectors, check log, and execution receipt before reading any main DSEL6 numerical output. The main DSEL6 implementation was never read or imported. The subsequent comparison first verified that the independent script and every recorded independent output still matched the saved execution receipt.

`PRE_DECOMPOSITION_METHOD_REVIEW.md`, `INDEPENDENT_REVIEW_PLAN.json`, and `prespec_review_receipt.json` preserve the pre-freeze review state. `INDEPENDENT_RECONSTRUCTION_NOTE.md` preserves the stage after independent calculation and before comparison. This final report and the two execution/comparison receipts provide the completed status.

## 2. Primary coverage

| Checked item | Coverage |
|---|---:|
| Target colony-date contexts | 75 |
| German source contexts / positive EP samples | 20 / 185 |
| Categories / saved models | 352 / 4 |
| Context-category loss components | 105,600 |
| Context-category comparative gain components | 52,800 |
| Saved primary Hellinger scores recovered | 300 |
| Aggregate groups | 11 |
| Aggregate category rows | 3,872 |
| Positive/negative/net/absolute budget rows | 22 |
| Per-species/comparator top-ten rows | 40 |
| Shared ranking categories | 352 |
| Figure rows, including signed Other | 18 |

The 11 groups are seven colonies, two species, species-balanced overall, and the secondary equal-colony overall. The comparison includes complete observed and predicted vectors, all four losses, both gains, alternative overlap components, probability offsets, saved membership IDs, source/target support, weights, source and target arithmetic compositions, colony-sign counts, shares, complete shared ranking, and displayed values.

The independent reconstruction's largest difference from an arithmetic identity or saved DSEL5 value was `6.661338147750939e-16`. The comparison against main DSEL6 output had maximum difference `5.551115123125783e-17` and no failed checks. The check counts in the receipts include repeated membership and schema assertions; they are implementation checks, not independent scientific tests.

The main implementation's separate self-check receipt reports PASS for all nine settings, with maximum error `7.771561172376096e-16`. This report does not extend independent PASS to the eight sensitivity settings.

## 3. Aggregation and attribution verified

Every loss component is calculated as `0.5*(sqrt(d_k)-sqrt(p_k))**2` within a target context. Context sums recover all saved Hellinger scores. Comparator loss minus MATCHED loss defines gain; positive values favor MATCHED. No loss of an averaged composition substitutes for the mean of context losses.

Target weights independently match equal dates within colony, equal colonies within species, and equal species overall. For colony and species means, saved global weights are renormalized inside that group. The secondary overall retains equal target-colony weighting. The source arithmetic mean is built from equal rounds within each source colony and equal source colonies within species. These arithmetic compositions remain distinct from saved predictions.

Positive and negative budgets are computed after category gains are averaged within a group, before any Other grouping. They obey `net = positive - negative`, and their sum is the absolute budget. Favorable and unfavorable shares use their respective budgets. No fraction uses the potentially near-zero net gain as a denominator.

The alternative identity holds for every component:

`gain_k = overlap_gain_k + 0.5*(p_comparator,k - p_MATCHED,k)`.

Offset terms sum to zero within every complete context. Under equal-species weighting, MATCHED and SWAPPED exchange predictions, and the offset also cancels category by category in the overall aggregate. That last agreement follows from symmetry and is not separate biological evidence.

## 4. Material interpretation limits observed in the fixed outputs

### Allocation changes many leading directions

The table below describes only the ten categories already selected by the frozen primary absolute-gain rule for each species/comparator. A strict reversal has opposite nonzero signs under the two allocations. A change to zero is reported separately. Direction uses the frozen `1e-12` tolerance.

| Target species | Comparator | Same direction | Strict nonzero reversal | Nonzero primary to zero overlap |
|---|---|---:|---:|---:|
| P. auritus | POOL | 1 | 6 | 3 |
| P. auritus | SWAPPED | 1 | 5 | 4 |
| P. austriacus | POOL | 1 | 2 | 7 |
| P. austriacus | SWAPPED | 2 | 1 | 7 |

For example, auritus versus POOL gives Forficulidae gain `-0.02339739461114283` under the declared squared-residual allocation but overlap gain `+0.007375128106106716`. Tettigoniidae is `-0.013893786926526467` versus `+0.0018193010175174943`. A zero observed target component has zero overlap gain, yet its squared-residual gain can remain nonzero through the probability-offset term.

These are valid differences between additive representations of the same total contrast. The fixed primary allocation remains in force, and the full alternative table is retained. A family may be described as contributing under that declared allocation; it must not be presented as a uniquely identified ecological driver.

### Unseen categories contribute absolute error, but no learned-model advantage

There are 261 categories undetected in the selected German training contexts, of which 17 are absent from the full German taxonomy dictionary. Their three learned-model probabilities are identical, and both learned-model contrast gains are zero. The following species means retain all those categories, including ones unobserved in the target.

| Target species | Training-unseen target mass | MATCHED absolute loss from those categories | MATCHED gain vs either learned comparator |
|---|---:|---:|---:|
| P. auritus | 0.07834521057711585 | 0.043874484207933204 | 0 |
| P. austriacus | 0.02238383002420436 | 0.01789349860759045 | 0 |

Their absolute error therefore cannot explain the comparative ranking between the three learned models. This statement concerns the fixed model probabilities; it does not establish ecological absence, prey supply, or absence from a broader sampling universe.

### Display accounting is complete

The shared top-eight figure order is Forficulidae, Tettigoniidae, Crambidae, Phalangiidae, Muscidae, Lauxaniidae, Curculionidae, and Geometridae. It follows the frozen mean of the two absolute species gains, not average ranks or the absolute species-balanced net. The ninth row is the signed sum of all omitted components. Both species' nine displayed rows recover their full contrast. Full positive/negative budgets are calculated before this grouping because the Other row can conceal cancellation.

This numerical review covers the saved figure values and ranking rules. It does not claim to have visually inspected a rendered figure.

## 5. Artifacts and reproduction

Executed scripts are `independent_primary_decomposition.py` and `compare_primary_decomposition.py`. Detailed receipts are `independent_execution_receipt.json` and `independent_comparison_receipt.json`; their check logs are `independent_checks.json` and `comparison_checks.json`. Complete independent contributions and aggregate/family tables are compressed TSVs in this review directory. Full target/source membership, score recovery, budgets, ranking, figure values, and unseen-category summaries are also retained.

Actual execution commands, from the shared project scratch root:

```bash
python dsel6_review/independent_primary_decomposition.py --input dsel5_results --specification repo_stage/prospective/diet_selection_transfer/dsel6_loss_decomposition --output dsel6_review
python dsel6_review/compare_primary_decomposition.py --independent dsel6_review --main dsel6_results
```

When reproducing an archive under another root, supply its equivalent paths through these explicit arguments. Compact staging should preserve executed code bytes and receipts; full vectors and large check logs remain in the complete artifact.

No additional fitting, testing, exclusion, taxonomy change, or setting was introduced. DSEL5's original broad-transfer decisions remain unchanged.

# B59D executed decision — both lineages improve mapped-positive area predictions, different gain partition

2026-12-06 JST. Run [47626426629](https://github.com/zuizui0223/batter/actions/runs/47626426629), job146008817543. Artifact15978196056 SHA256 82c3cfb5e2f7ae0daecc38f81eb08de6e8741a7291b0bccc650f9f7154087954. Source B58H and B59C pinned result archives verified, published MSE replay within 5e-9, exact additive partition closure within 1e-12. Zero model refits.

| Lineage | Mapped-positive held rows | Weighted positive support | Positive-area conditional MSE baseline → resource | Zero-area conditional MSE baseline → resource | Positive-area share of total gain |
|---|---:|---:|---:|---:|---:|
| New World | 201/802 | .288420 | .114673727→.103551926 (9.70% less) | .061215608→.036508776 (40.36% less) | .003207749/.020788639=15.43% |
| Old World | 73/1558 | .043464 | .203052009→.173011051 (14.79% less) | .008275858→.008017618 (3.12% less) | .001305690/.001552706=84.09% |

Mean gains across held groups containing any positive mapped row: New World .024347959 (4/6 groups positive), Old World .000721552 (5/6). Leave-one-group mean gain range New World [.009686225,.023419091]; Old World [.000873517,.003101355], all positive. Positive-area contribution within these six groups is positive in 3/6 for each lineage, not uniform. New World all 14 species have positive mapped held rows; Old World 10/34 (20/34 vary across all analysis areas, not all evaluated). The large difference in positive support, geographic windows and roster prohibits direct mechanistic attribution of gain-partition differences to lineage or foraging strategy. No new p-values, no refits, not a presence-only model, no verified local occurrences. Relative improvements on outcome-stratified held rows are descriptive diagnostics, not a new confirmatory test.

Decision: BOTH_LINEAGES_MAPPED_POSITIVE_GAIN_RETAIN_PARTITION_CONTRAST_DESCRIPTIVE. Resource prediction recurrence is not solely driven by zeros; does not identify food limitation, evolutionary adaptation, causal mediation, fruit height, or vertical niche. Next distinct validation should match geographic support and evaluate actual resource presentation/access, not rerun the same model. Main unchanged.

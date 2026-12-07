# Phylogenetic meta-regression: held-forest validation (2026-12-07)

Source: successful workflow [47763988027](https://github.com/zuizui0223/batter/actions/runs/47763988027), commit 7a9469e70ae6d89ec00352dbb600907031cc6ad0. Both methods passed the variance/objective reproduction tolerance in the workflow, independently of the preceding JavaScript optimizer. Same underlying field data, not independent ecological replication.

| Method | Support | Forests | Null loss | IID species loss | Phylogenetic loss | Phylogenetic wins vs null | vs IID |
|---|---|---:|---:|---:|---:|---:|---:|
| capture | all | 16 | 0.689726 | 0.644888 | 0.609942 | 11 | 11 |
| capture | known | 16 | 0.684500 | 0.624407 | 0.596913 | 12 | 12 |
| capture | novel | 14 | 0.696124 | 0.682849 | 0.588200 | 12 | 11 |
| acoustic | all | 9 | 0.690579 | 0.652200 | 0.583868 | 7 | 7 |
| acoustic | known | 8 | 0.704443 | 0.648451 | 0.553203 | 8 | 8 |
| acoustic | novel | 7 | 0.661694 | 0.662580 | 0.693643 | 2 | 2 |

Loss is marginal upper-record Bernoulli cross entropy, averaged over repeated conditions, species, then forests. Novel means a species absent from training forests, but represented in the fixed phylogenetic tree; not an unobserved clade or independent region. Models are re-estimated inside each training fold, marginalizing unobserved forest and species-by-forest effects. Scores are observational allocation, not occupancy or true abundance. The relative improvement versus null is 11.57% and 15.45% for all capture and acoustic records, and 15.50% vs -4.83% for novel species. The aggregate improvement does not imply all forests benefit. No inference for differences between methods is claimed.

Preserve capture-based extrapolation as a candidate, but do not extrapolate acoustic allocation to unseen taxa based on these results. The next step is a five-forest blocked check and matched-support projection using the same archived horizontal scores; separate forest height response from the phylogenetic baseline. The geographic support and original horizontal model are not revalidated by this analysis.

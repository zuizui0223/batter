"""Additional exploratory multiplicity sensitivity for the corrected A/B dataset.

Run after recheck.py. The original prespecified slope/contrast tests were
unsuccessful; this post-hoc Holm calculation is not a preregistered test.
"""
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
q = pd.read_csv(HERE / 'results/partial.csv').set_index('test')
groups = ['A insect-eaters, nets and sight', 'B other Phyllostomidae, nets']
rows = []
for group in groups:
    for digit in ('third', 'fifth'):
        rows.append(dict(test=group, digit=digit, partial_r=q.loc[group, digit],
                         p_pair_tree=q.loc[group, digit+'_pair_tree']))
result = pd.DataFrame(rows)
p = result.p_pair_tree.to_numpy()
order = np.argsort(p)
adjusted = np.empty(len(p))
adjusted[order] = np.minimum(1, np.maximum.accumulate(
    p[order] * np.arange(len(p), 0, -1)))
result['holm_four_exploratory'] = adjusted
result.to_csv(HERE / 'results/exploratory_holm.csv', index=False)
print(result.to_string(index=False))

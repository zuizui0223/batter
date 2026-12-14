#!/usr/bin/env python3
"""Render frozen DSEL6 display rows; no fits, rankings or response changes."""
from pathlib import Path
import argparse
import hashlib
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--results', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    rows_path = args.results / 'display_top8_other.tsv'
    budget_path = args.results / 'gain_budgets.tsv'
    rows = pd.read_csv(rows_path, sep='\t', keep_default_na=False)
    budgets = pd.read_csv(budget_path, sep='\t', keep_default_na=False)
    species = ['Plecotus auritus', 'Plecotus austriacus']
    colors = {'negative': '#B84A32', 'positive': '#1D7897', 'ink': '#24323C'}
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 13,
                         'svg.fonttype': 'none', 'axes.labelcolor': colors['ink'],
                         'text.color': colors['ink'], 'xtick.color': '#53616D',
                         'ytick.color': colors['ink']})
    fig, axes = plt.subplots(1, 2, figsize=(17, 10), sharex=True)
    fig.subplots_adjust(left=.137, right=.975, top=.785, bottom=.275, wspace=.40)
    fig.suptitle('Same total contrast, different family allocations',
                 x=.045, y=.973, ha='left', fontsize=27, fontweight='bold')
    fig.text(.045, .918,
             'DSEL6  |  Saved primary prediction: same species (MATCHED) versus both species pooled (POOL)',
             fontsize=14, color='#53616D')
    handles = [Patch(facecolor=colors['negative'], label='Primary allocation: favors POOL'),
               Patch(facecolor=colors['positive'], label='Primary allocation: favors MATCHED'),
               Line2D([], [], marker='o', linestyle='none', markersize=8,
                      markerfacecolor='white', markeredgecolor=colors['ink'],
                      markeredgewidth=1.8, label='Alternative overlap allocation')]
    fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(.041, .885),
               frameon=False, ncol=3, fontsize=12, handlelength=1.5, columnspacing=2.0)
    numerical_receipt = []
    for i, (ax, sp) in enumerate(zip(axes, species)):
        t = rows[(rows.setting == 'primary') & (rows.species == sp) &
                 (rows.comparator == 'POOL')].sort_values('display_order')
        b = budgets[(budgets.setting == 'primary') & (budgets.species == sp) &
                    (budgets.aggregation == 'species') & (budgets.comparator == 'POOL')].iloc[0]
        assert len(t) == 9 and t.iloc[-1]['n_categories'] == 344
        assert abs(t.mean_gain.sum() - b.net_gain) < 1e-12
        assert abs(t.mean_overlap_gain.sum() - b.net_gain) < 1e-12
        y = np.arange(len(t))
        for yi in y:
            if yi % 2 == 0:
                ax.axhspan(yi-.46, yi+.46, color='#F1F4F7', zorder=0)
        ax.axhline(7.5, color='#B6C0C8', lw=1)
        bar_colors = [colors['positive'] if v >= 0 else colors['negative'] for v in t.mean_gain]
        ax.barh(y, t.mean_gain, height=.47, color=bar_colors, zorder=3)
        ax.scatter(t.mean_overlap_gain, y, s=68, facecolors='white',
                   edgecolors=colors['ink'], linewidths=1.8, zorder=5)
        ax.axvline(0, color='#687581', lw=1.3, linestyle=(0,(4,3)), zorder=2)
        ax.set_yticks(y, [c if c != 'All other categories' else 'Other 344 categories' for c in t.category])
        ax.set_ylim(8.65, -.65)
        ax.set_xlim(-.103, .058)
        ax.set_xticks([-.10, -.05, 0, .05], ['−0.10', '−0.05', '0', '+0.05'])
        ax.grid(axis='x', color='#DAE1E7', linewidth=.8, zorder=0)
        ax.set_axisbelow(True)
        ax.set_xlabel(r'Gain in $H^2$  (POOL − MATCHED)', labelpad=12, fontsize=13)
        ax.tick_params(axis='y', length=0, labelsize=12.5)
        for side in ['top','right','left']:
            ax.spines[side].set_visible(False)
        ax.spines['bottom'].set_color('#9AA8B4')
        short = sp.replace('Plecotus ', 'P. ')
        ax.set_title(f'{chr(65+i)}   {short}', loc='left', fontstyle='italic',
                     fontsize=20, fontweight='bold', pad=34)
        ax.text(0, 1.028,
                f'{int(b.n_colonies)} colonies · {int(b.n_contexts)} pools   |   Total gain {b.net_gain:+.4f} in both allocations',
                transform=ax.transAxes, fontsize=11.5, color='#53616D')
        numerical_receipt.append({'species': sp, 'net_gain': float(b.net_gain),
                                  'displayed_primary_sum': float(t.mean_gain.sum()),
                                  'displayed_overlap_sum': float(t.mean_overlap_gain.sum()),
                                  'categories': t.category.tolist()})
    fig.text(.045, .200,
             'Bars and open circles sum to the same species-level contrast. Individual category signs can differ.',
             fontsize=15, fontweight='bold')
    fig.text(.045, .154,
             r'Primary: $½[(√d-√p_{POOL})^2-(√d-√p_{MATCHED})^2]$;  alternative: $√d(√p_{MATCHED}-√p_{POOL})$.',
             fontsize=13)
    fig.text(.045, .111,
             'Eight rows were selected by the mean absolute primary gain across both species; Other sums all remaining categories.',
             fontsize=12.5, color='#53616D')
    fig.text(.045, .072,
             'Weights: equal dates within colony, then equal colonies within species. Contributions are descriptive loss accounting.',
             fontsize=12.5, color='#53616D')
    fig.text(.045, .033,
             'No refitting or causal prey effects. Full category tables retain positive/negative cancellation and unobserved categories.',
             fontsize=12.5, color='#53616D')
    stem = 'batter_dsel6_loss_decomposition'
    outputs = {}
    for suffix in ['png', 'svg']:
        path = args.output / f'{stem}.{suffix}'
        fig.savefig(path, dpi=240, facecolor='white')
        outputs[path.name] = {'bytes': path.stat().st_size, 'sha256': sha256(path)}
    plt.close(fig)
    receipt = {'figure': stem, 'scope': 'primary MATCHED versus POOL, fixed top8 plus Other',
               'input_files': {p.name: {'sha256': sha256(p), 'path': str(p.resolve())}
                               for p in [rows_path, budget_path]},
               'script_sha256': sha256(__file__), 'outputs': outputs,
               'display_check': numerical_receipt, 'new_fits_or_rank_selection': False,
               'protocol_commit': '51c520abc19e7ca01365a724dcaeda8c46caa473',
               'matplotlib': matplotlib.__version__, 'pandas': pd.__version__}
    (args.output / f'{stem}_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps({'outputs': outputs, 'display_sums_verified': True}))


if __name__ == '__main__':
    main()

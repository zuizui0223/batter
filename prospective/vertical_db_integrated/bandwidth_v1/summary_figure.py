"""Key numbers (summary.json) and a per-source forest plot of Spearman rho between log search-call
bandwidth and within-source vertical rank (LDC bats).  Usage: python summary_figure.py OUTDIR"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import norm
o = Path(sys.argv[1])
R = pd.read_csv(o / 'source_tests.csv'); P = pd.read_csv(o / 'pooled.csv'); M = pd.read_csv(o / 'species_models.csv')
C = pd.read_csv(o / 'pair_concordance.csv')
R = R[(R.trait == 'log_band') & R.ldc_only & R.rho.notna() & (R.n >= 5)].copy()
def pool(D):
    z = np.arctanh(D.rho.clip(-.999, .999)); w = D.n - 3
    m = (z * w).sum() / w.sum(); se = 1 / np.sqrt(w.sum())
    return dict(sources=int(len(D)), pairs=int(D.n.sum()), rho=float(np.tanh(m)), lo=float(np.tanh(m - 1.96 * se)),
                hi=float(np.tanh(m + 1.96 * se)), p=float(2 * norm.sf(abs(m / se))))
summ = {g: pool(R[R.group == g]) for g in ['acoustic_discovery', 'acoustic_replication', 'isotope', 'capture', 'array_nonforest']}
summ['acoustic_replication_excluding_bialowieza_new_plots'] = pool(R[(R.group == 'acoustic_replication') & (R.source_id != 'A+:erasmy_new_plots')])
pick = lambda m, p, t: M[(M.model == m) & (M.predictors == p) & (M.term == t)].iloc[0][['beta', 'lo', 'hi', 'p', 'n_landscapes', 'n_species']].to_dict()
summ['species_models'] = {k: pick(*v) for k, v in {
    'discovery_band': ('acoustic_discovery', 'log_band', 'log_band'), 'replication_band': ('acoustic_replication', 'log_band', 'log_band'),
    'all_acoustic_band': ('acoustic_all', 'log_band', 'log_band'), 'vespertilionidae_band': ('acoustic_vespertilionidae', 'log_band', 'log_band'),
    'band_given_pf': ('acoustic_all|call_cc', 'log_band+log_pf', 'log_band'), 'pf_given_band': ('acoustic_all|call_cc', 'log_band+log_pf', 'log_pf'),
    'band_given_dur': ('acoustic_all|call_cc', 'log_band+log_dur', 'log_band'), 'dur_given_band': ('acoustic_all|call_cc', 'log_band+log_dur', 'log_dur'),
    'band_given_mass': ('acoustic_all|call_cc', 'log_band+log_mass', 'log_band'),
    'band_given_ar': ('acoustic_all|ar_cc', 'log_band+log_ar', 'log_band'), 'ar_given_band': ('acoustic_all|ar_cc', 'log_band+log_ar', 'log_ar'),
    'capture_all_band': ('capture_all', 'log_band', 'log_band'), 'capture_phyllostomid_band': ('capture_phyllostomid', 'log_band', 'log_band'),
    'capture_non_phyllostomid_band': ('capture_non_phyllostomid', 'log_band', 'log_band')}.items()}
summ['pair_concordance'] = C.to_dict('records')
(o / 'summary.json').write_text(json.dumps(summ, indent=1, default=float))

lab = {'acoustic_discovery': 'Acoustic, discovery forests', 'acoustic_replication': 'Acoustic, not used before',
       'isotope': 'Stable isotope (food height)', 'capture': 'Mist-net capture', 'array_nonforest': '3D array, open sites'}
order = ['acoustic_discovery', 'acoustic_replication', 'isotope', 'capture', 'array_nonforest']
R['g'] = pd.Categorical(R.group, order); R = R.sort_values(['g', 'rho'], ascending=[True, False])
fig, ax = plt.subplots(figsize=(6.4, 9.6))
y = 0; ticks, names = [], []
ink, mute = '#1f1f1f', '#8a8a8a'
for g in order:
    D = R[R.group == g]
    for _, r in D.iterrows():
        se = 1 / np.sqrt(max(r.n - 3, 1)); z = np.arctanh(np.clip(r.rho, -.999, .999))
        ax.plot([np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)], [y, y], color=mute, lw=1)
        ax.plot(r.rho, y, 'o', ms=4 + r.n / 6, color='#3a6ea5' if g.startswith('acoustic') else '#7a7a7a', mec='white', mew=.6)
        ticks.append(y); names.append(f"{r.source_id.split(':', 1)[1].replace('acoustic_', '').replace('capture_', '')}  (n={int(r.n)})"); y += 1
    s = summ[g]
    ax.fill([s['lo'], s['rho'], s['hi'], s['rho']], [y, y - .35, y, y + .35], color=ink)
    ticks.append(y); names.append(f"{lab[g]}: pooled {s['rho']:.2f} [{s['lo']:.2f}, {s['hi']:.2f}]"); y += 1.8
ax.axvline(0, color=mute, lw=.8, ls='--')
ax.set_yticks(ticks, names, fontsize=7.5); ax.invert_yaxis()
ax.set_xlabel('Spearman ρ: log search-call bandwidth vs vertical rank\n(negative = narrower band is higher)', fontsize=8.5)
ax.set_xlim(-1.05, 1.05)
for s_ in ['top', 'right']: ax.spines[s_].set_visible(False)
ax.tick_params(axis='x', labelsize=8)
fig.tight_layout(); fig.savefig(o / 'bandwidth_by_source.png', dpi=200)
print(json.dumps({k: v for k, v in summ.items() if k != 'pair_concordance'}, indent=1, default=float))

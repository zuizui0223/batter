"""Guild-specific axes of the vertical niche: formal guild contrasts and the central figure.

Refits the guild model of bandwidth_v2 (all forest sources: acoustic, capture, isotope; LDC bats; species
with both bandwidth and D3/D5) keeping the coefficient covariance, and tests
  band slope (aerial insectivores) - band slope (Phyllostomidae)
  ratio slope (Phyllostomidae) - ratio slope (aerial insectivores)
with Wald t (df = landscapes - 1).  The figure shows species mean within-source rank against each trait
by guild (2 x 2), with the model slopes, and the pair contests from contest.csv.
Usage: python guild_figure.py scores_with_ratio.csv contest_boot_species_all.csv OUTDIR
"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import t as tdist
from scipy.linalg import null_space, block_diag, cho_factor, cho_solve
from scipy.optimize import minimize
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

S = pd.read_csv(sys.argv[1]); C = pd.read_csv(sys.argv[2]); out = Path(sys.argv[3]); out.mkdir(parents=True, exist_ok=True)

def reml(X, y, Ds):
    B = null_space(X.T); r = B.T @ y
    H = np.array([B.T @ D @ B for D in Ds]); I = np.eye(len(r))
    def obj(h):
        Lc = cho_factor(I + np.tensordot(h, H, axes=1))
        inv = cho_solve(Lc, I); w = inv @ r; var = r @ w / len(r)
        return 2 * np.log(np.diag(Lc[0])).sum() + len(r) * np.log(var), np.einsum('ij,kij->k', inv - np.outer(w, w) / var, H)
    opt = minimize(obj, np.full(len(Ds), .25), jac=True, bounds=[(0, None)] * len(Ds), method='L-BFGS-B', options={'maxls': 60})
    Lc = cho_factor(np.eye(len(y)) + sum(h * D for h, D in zip(opt.x, Ds)))
    W = cho_solve(Lc, X); G = np.linalg.inv(X.T @ W)
    beta = G @ W.T @ y; e = y - X @ beta; var = e @ cho_solve(Lc, e) / len(r)
    return beta, G * var

def prepare(d):
    d = d.dropna(subset=['log_band', 'log_ratio_mix', 'family']).copy()
    g = d.groupby('source_id').score
    d = d[(g.transform('size') >= 3) & (g.transform('nunique') > 1)].sort_values(['source_id', 'key'])
    d['y'] = (d.groupby('source_id').score.rank() - 1) / (d.groupby('source_id').score.transform('size') - 1) - .5
    d['P'] = (d.family == 'Phyllostomidae').astype(float)
    return d

def fit(d, label):
    u = d.drop_duplicates('key')
    for c in ['log_band', 'log_ratio_mix']:
        z = (d[c] - u[c].mean()) / u[c].std()
        d[c + '_phyllo'] = z * d.P; d[c + '_other'] = z * (1 - d.P)
    xs = ['log_band_other', 'log_ratio_mix_other', 'log_band_phyllo', 'log_ratio_mix_phyllo', 'P']
    Q = block_diag(*[null_space(np.ones((1, len(h)))).T for _, h in d.groupby('source_id', sort=False)])
    Ds = [(Q @ pd.get_dummies(d[l], dtype=float).values) @ (Q @ pd.get_dummies(d[l], dtype=float).values).T for l in ['family', 'genus', 'key']]
    be, V = reml(Q @ d[xs].values, Q @ d.y.values, Ds)
    nl = d.landscape_id.nunique(); df = nl - 1; crit = tdist.ppf(.975, df)
    rows = [dict(model=label, term=x, beta=be[i], lo=be[i] - crit * np.sqrt(V[i, i]), hi=be[i] + crit * np.sqrt(V[i, i]),
                 p=2 * tdist.sf(abs(be[i] / np.sqrt(V[i, i])), df)) for i, x in enumerate(xs)]
    for name, cvec in [('band: other - phyllo', [1, 0, -1, 0, 0]), ('ratio: phyllo - other', [0, -1, 0, 1, 0]),
                       ('crossover: (band_phyllo - band_other) + (ratio_phyllo - ratio_other)', [-1, -1, 1, 1, 0])]:
        cv = np.array(cvec, float); est = cv @ be; se = np.sqrt(cv @ V @ cv)
        rows.append(dict(model=label, term=name, beta=est, lo=est - crit * se, hi=est + crit * se, p=2 * tdist.sf(abs(est / se), df)))
    for r in rows:
        r.update(n_landscapes=nl, n_sources=d.source_id.nunique(), n_species_phyllo=d[d.P == 1].key.nunique(), n_species_other=d[d.P == 0].key.nunique())
    return rows

ldc = S[~S.hdc]
base = prepare(ldc[ldc.group.isin(['acoustic_discovery', 'acoustic_replication', 'capture', 'isotope'])])
rows = fit(base.copy(), 'all_forest_sources')
rows += fit(prepare(ldc[ldc.group == 'capture']), 'capture_only')
R = pd.DataFrame(rows); R.to_csv(out / 'guild_contrasts.csv', index=False)
pd.set_option('display.width', 220)
print(R.round(3).to_string(index=False))

# species means for the figure (same species set and ranks as the model)
sp = base.groupby('key').agg(y=('y', 'mean'), n=('y', 'size'), band=('log_band', 'first'), ratio=('log_ratio_mix', 'first'),
                             P=('P', 'first'), family=('family', 'first'),
                             acoustic=('group', lambda s: s.str.startswith('acoustic').mean())).reset_index()
sp.to_csv(out / 'species_mean_ranks.csv', index=False)

# ------------------------------------------------------------------ figure
from matplotlib.ticker import NullFormatter, FixedLocator
BLUE, ORANGE, INK, MUTE, GRID = '#257de0', '#f47230', '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'font.size': 8.5, 'axes.edgecolor': MUTE, 'axes.labelcolor': INK, 'xtick.color': MUTE, 'ytick.color': MUTE,
                     'axes.titlesize': 9, 'axes.titleweight': 'bold'})
fig = plt.figure(figsize=(12, 7.2))
gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 1.25], wspace=.28, hspace=.5, left=.075, right=.9, top=.82, bottom=.13)
coef = R[R.model == 'all_forest_sources'].set_index('term')
for (ri, P, color, gname), (ci, trait, xlabel) in [(a_, b_) for a_ in [(0, 0., BLUE, 'Aerial insectivores'), (1, 1., ORANGE, 'Phyllostomidae')]
                                                    for b_ in [(0, 'band', 'Search-call bandwidth (kHz, log scale)'), (1, 'ratio', 'Finger ratio D3/D5 (log scale)')]]:
    ax = fig.add_subplot(gs[ri, ci])
    d = sp[sp.P == P]
    x = np.exp(d[trait]); w = d.n
    ax.axhline(0, color=GRID, lw=1, zorder=0)
    ax.scatter(x, d.y, s=14 + 7 * w, color=color, edgecolor='white', linewidth=.8, alpha=.9, zorder=3)
    b1, b0 = np.polyfit(d[trait], d.y, 1, w=np.sqrt(w))
    xx = np.linspace(d[trait].min(), d[trait].max(), 50)
    ax.plot(np.exp(xx), b0 + b1 * xx, color=INK, lw=1.6, zorder=4)
    term = ('log_band_' if trait == 'band' else 'log_ratio_mix_') + ('phyllo' if P else 'other')
    c = coef.loc[term]
    strong = c.lo > 0 or c.hi < 0
    neg = c.beta < 0
    ax.text(.97 if neg else .03, .97, f"β = {c.beta:+.2f}\n[{c.lo:+.2f}, {c.hi:+.2f}]", transform=ax.transAxes, va='top', ha='right' if neg else 'left',
            fontsize=8.5, color=INK if strong else MUTE, fontweight='bold' if strong else 'normal',
            bbox=dict(facecolor='white', edgecolor='none', alpha=.85, pad=1.5), zorder=6)
    ax.set_xscale('log')
    ax.xaxis.set_minor_formatter(NullFormatter()); ax.xaxis.set_minor_locator(FixedLocator([]))
    if trait == 'band':
        ax.set_xlim(2.5, 80); ax.xaxis.set_major_locator(FixedLocator([3, 5, 10, 20, 40, 70])); ax.set_xticklabels(['3', '5', '10', '20', '40', '70'])
    else:
        ax.set_xlim(1.1, 2.1); ax.xaxis.set_major_locator(FixedLocator([1.2, 1.4, 1.6, 1.8, 2.0])); ax.set_xticklabels(['1.2', '1.4', '1.6', '1.8', '2.0'])
    ax.set_ylim(-.56, .56); ax.set_yticks([-.5, 0, .5]); ax.set_yticklabels(['lowest', '', 'highest'] if ci == 0 else ['', '', ''])
    if ci == 0:
        ax.set_ylabel('mean vertical rank within source', color=INK)
    ax.set_xlabel(xlabel, fontsize=8)
    for s_ in ['top', 'right']: ax.spines[s_].set_visible(False)
    ax.set_title(f"{'ABCD'[ri * 2 + ci]}   {gname} ({len(d)} spp)", loc='left', color=INK)
# contest panel: species-bootstrap 95% intervals (contest_boot.py)
ax = fig.add_subplot(gs[:, 2])
order = [('forest_aerial_insectivores', 'Aerial insectivores, all forest data', BLUE, 1.),
         ('europe_forest_acoustic', 'of which Europe, acoustic', BLUE, .5),
         ('capture_non_phyllostomid', 'of which mist nets', BLUE, .5),
         ('forest_phyllostomidae', 'Phyllostomidae, all forest data', ORANGE, 1.),
         ('europe_open_array', 'Open sites, 3D array (no forest)', '#9c9c9c', 1.)]
Cc = C.set_index('set')
for k, (key, name, color, al) in enumerate(order):
    r = Cc.loc[key]; v = r.band_wins * 100
    ax.barh(k, v - 50, left=50, height=.42, color=color, alpha=al, edgecolor='white', linewidth=2)
    ax.plot([r.lo * 100, r.hi * 100], [k, k], color=INK, lw=1.1)
    ax.text(11, k - .27, name, ha='left', va='bottom', fontsize=8.3, color=INK, fontweight='bold' if al == 1 else 'normal', bbox=dict(facecolor='white', edgecolor='none', pad=.8), zorder=5)
    ax.text(101, k, f"{v:.0f}% [{r.lo*100:.0f}, {r.hi*100:.0f}]\n{int(r.disagree_pairs)} pairs, {int(r.species)} spp", va='center', ha='left', fontsize=7.3, color=INK)
ax.axvline(50, color=MUTE, lw=1)
ax.set_yticks([]); ax.set_ylim(len(order) - .4, -.85)
ax.set_xlim(10, 100); ax.set_xticks([10, 30, 50, 70, 90])
ax.set_xlabel('% of disagreeing pairs in which bandwidth picked the higher species\n(bar = estimate; line = 95% species bootstrap)', fontsize=8)
ax.text(48, -.72, '← D3/D5 more often right', ha='right', fontsize=7.5, color=MUTE)
ax.text(52, -.72, 'bandwidth more often right →', ha='left', fontsize=7.5, color=MUTE)
for s_ in ['top', 'right', 'left']: ax.spines[s_].set_visible(False)
ax.set_title('E   When the two traits point opposite ways', loc='left', color=INK)
fig.suptitle('Call bandwidth and finger ratio (D3/D5) against vertical rank, by guild', x=.075, y=.975, ha='left', fontsize=11.5, fontweight='bold', color=INK)
fig.text(.075, .875, 'A–D: species means of within-source vertical rank (acoustic, mist-net and isotope sources; 34 landscapes); point size = number of sources.\n'
         'Black line = unadjusted weighted fit. β = slope per SD from the joint REML model (both traits, family/genus/species random effects), 95% CI; bold = CI excludes 0.',
         fontsize=7.8, color=MUTE, ha='left', va='bottom', linespacing=1.4)
fig.savefig(out / 'guild_axes_figure.png', dpi=220)
fig.savefig(out / 'guild_axes_figure.pdf')
json.dump(dict(species_other=int((sp.P == 0).sum()), species_phyllo=int((sp.P == 1).sum())), open(out / 'figure_counts.json', 'w'))

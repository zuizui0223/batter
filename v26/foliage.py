"""GEDI 0–10 m fraction and signed within-dyad gaps. python foliage.py [repo_root] [output_dir]"""
from pathlib import Path
from itertools import combinations
import base64
import hashlib
import io
import json
import sys
import zipfile

import numpy as np
import pandas as pd


def paired_records(root):
    q = root / 'prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence'
    p = root / 'prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
    with zipfile.ZipFile(io.BytesIO(base64.b64decode(p.read_bytes()))) as z:
        a = pd.read_csv(z.open('pair_decisions_v09.csv'))
    c = pd.read_csv(q/'castillo2020_table1_means.csv').query("flag=='ok'").set_index('species')
    assert c.index.is_unique
    b = a.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>=5 and digit_unflagged==1")
    b = b[(~b.landscape_id.isin(['Pinkaiti','Catuaba','Tolima','PedrasGrandes'])) & b.taxon_key.isin(c.index)].copy()
    b['R'] = b.taxon_key.map(c.LD3 / c.LD5)
    assert not b.duplicated(['panel_id','taxon_key']).any()
    assert (b.upper_count+b.lower_count == b.count_total).all() and np.isfinite(b.R).all()
    b['pct'] = 100*b.upper_count/(b.upper_count+b.effort_ratio*b.lower_count)
    # Common within-panel effort cancels in the log-odds difference.
    b['lod'] = np.log((b.upper_count+.5)/(b.lower_count+.5))-np.log(b.effort_ratio)
    path = q/'gedi_profile_results.json'
    assert hashlib.sha256(path.read_bytes()).hexdigest() == 'c2efa6a9a6fa18720f2cbaf40f48beaf2d4241049119943e444bcf8fb7e6b560'
    sites = pd.DataFrame(json.loads(path.read_text())['sites']).set_index('forest')
    profile = np.asarray(sites.profile.to_list())
    assert sites.index.is_unique and np.allclose(profile[:,:2].sum(1)/profile.sum(1), sites.low_0_10)
    rec = []
    for panel, g in b.groupby('panel_id'):
        assert g.effort_ratio.nunique() == g.landscape_id.nunique() == 1
        for h, l in combinations(g.sort_values('R',ascending=False).itertuples(), 2):
            assert h.R > l.R
            delta = h.upper_count*l.count_total-l.upper_count*h.count_total
            gap = h.pct-l.pct
            assert np.sign(delta) == np.sign(round(gap, 10))
            rec.append([h.taxon_key,l.taxon_key,h.landscape_id,panel,min(h.count_total,l.count_total),
                        int(delta==0),gap,h.lod-l.lod])
    d = pd.DataFrame(rec,columns='high low forest panel min_n tie gap logodds'.split())
    non_ties = d[d.tie==0]
    assert (len(non_ties),non_ties.forest.nunique(),len(non_ties.drop_duplicates(['high','low']))) == (769,14,455)
    d['x'] = 10*d.forest.map(sites.low_0_10)  # one unit corresponds to +10 percentage points
    print('Forests without GEDI:', sorted(set(d.loc[d.x.isna(),'forest'])))
    return d.dropna(subset=['x'])


def aggregate(d, n):
    # Pair only species observed together in a panel, then weight those panels equally within dyad-forest.
    x = d[d.min_n>=n].groupby(['high','low','forest'],as_index=False).agg(
        x=('x','first'),gap=('gap','mean'),logodds=('logodds','mean'),
        panels=('panel','size'),ties=('tie','sum'))
    x['absolute'] = x.gap.abs()  # supplemental diagnostic, absolute value of the mean signed gap
    return x


def fit(x, min_forests):
    g = x.groupby(['high','low'])
    sizes = g.x.transform('size')
    y = x[sizes>=min_forests].copy()
    g = y.groupby(['high','low'])
    w = 1/g.x.transform('size')
    v = y[['x','gap','logodds','absolute']]-g[['x','gap','logodds','absolute']].transform('mean')
    leverage = (w*v.x**2).sum()
    assert leverage > 0 and np.isclose(w.sum(),g.ngroups)
    slopes = (v[['gap','logodds','absolute']].mul(w*v.x,axis=0).sum()/leverage).values
    # Verify through the equivalent all-forest-pairs identity with weight 1/n_forest^2 per contrast.
    contrasts = np.zeros(4)
    for _, arr in g[['x','gap','logodds','absolute']]:
        z = arr.to_numpy()
        i, j = np.triu_indices(len(z),1)
        delta = z[i]-z[j]
        contrasts += delta[:,0] @ delta / len(z)**2
    assert np.allclose(contrasts[1:]/contrasts[0], slopes)
    return dict(taxa=len(set(y.high)|set(y.low)), forests=y.forest.nunique(), dyads=g.ngroups,
                dyad_forests=len(y),panel_comparisons=y.panels.sum(),tied_panels=y.ties.sum(),
                min_low_pct=10*y.x.min(),max_low_pct=10*y.x.max(),
                signed_pp_per10=slopes[0],logodds_per10=slopes[1],absolute_pp_per10=slopes[2])


def main(root, out):
    out.mkdir(exist_ok=True,parents=True)
    d = paired_records(root)
    results, deletions = [], []
    for n in (5,10):
        x = aggregate(d,n)
        for k in (2,3):
            eligible = x[x.groupby(['high','low']).x.transform('size')>=k]
            case = dict(min_captures=n,min_forests=k)
            full = fit(eligible,k)
            for forest in sorted(set(eligible.forest)):
                z = eligible[eligible.forest!=forest]
                # Reapply the original threshold. Also retain originally eligible dyads with >=2 remaining.
                for threshold in sorted({k,2},reverse=True):
                    deletions.append(dict(**case,omitted=forest,remaining_min=threshold,**fit(z,threshold)))
            loo = pd.DataFrame([r for r in deletions if r['min_captures']==n and r['min_forests']==k and r['remaining_min']==k])
            beta = loo.signed_pp_per10
            results.append(dict(**case,**full,loo_min=beta.min(),loo_min_omit=loo.omitted[beta.idxmin()],
                                loo_max=beta.max(),loo_max_omit=loo.omitted[beta.idxmax()],
                                loo_positive=(beta>0).sum(),loo_negative=(beta<0).sum()))
    summary = pd.DataFrame(results)
    print(summary.round(4).to_string(index=False))
    summary.to_csv(out/'profile.csv',index=False)
    pd.DataFrame(deletions).to_csv(out/'profile_loo.csv',index=False)


if __name__ == '__main__':
    main(Path(sys.argv[1] if len(sys.argv)>1 else Path(__file__).resolve().parents[1]),
         Path(sys.argv[2] if len(sys.argv)>2 else Path(__file__).resolve().parent))

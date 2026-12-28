"""Recompute scores, diet group means, coverage, source cohort identities."""
from pathlib import Path
import numpy as np,pandas as pd,json
o=Path(__file__).resolve().parent
def read(n):return pd.read_csv(o/n if (o/n).exists() else o/(n+'.gz'))
s=json.loads((o/'summary.json').read_text())
a=read('matched_prey_audit.csv')
p=read('bat_diet_profiles.csv')
for r in p.itertuples():
    d=a[(a.trait_source==r.trait_source)&(a.accepted_key==r.accepted_key)]
    if r.mode=='strict':d=d[~d.order_conflict]
    d=d.dropna(subset=[r.endpoint]).drop_duplicates(['study','prey'])
    assert d.prey.nunique()==r.matched_prey and d.study.nunique()==r.matched_studies
    np.testing.assert_allclose(d.groupby('study')[r.endpoint].mean().mean(),r.value,atol=1e-9)
    np.testing.assert_allclose(r.matched_prey/r.all_exact_prey,r.coverage,atol=1e-10)
assert s['sources']['logghe_species']==4874
ind=read('independent_sample_prey_links.csv')
assert set(ind.accepted_key)=={'plecotus_auritus','plecotus_austriacus','plecotus_macrobullaris','nyctalus_leisleri'}
assert not ind.duplicated(['accepted_key','study','prey','original_order','sample']).any()
assert ind[ind.study.str.startswith('Bourlat')]['sample'].nunique()==9
q=read('trait_predictions.csv')
np.testing.assert_allclose((q.actual-q.prediction)**2,q.sqerr,atol=1e-9)
keys=['endpoint','cohort','group','model']
z=q.groupby(keys).sqerr.mean();c=read('trait_scores.csv').set_index(keys)
np.testing.assert_allclose(z.sort_index(),c.mse.sort_index(),atol=1e-9)
for _,g in q.groupby(keys[:-1]):
    sets=[set(zip(i.bat,i.held)) for _,i in g.groupby('model')]
    assert all(i==sets[0] for i in sets)
assert q.train_n.ge(10).all()
qg=read('trait_gains.csv')
for r in qg.itertuples():
    d=q[(q.endpoint==r.endpoint)&(q.cohort==r.cohort)&(q.group==r.group)].pivot(index=['bat','held'],columns='model',values='sqerr')
    g=d[r.base]-d[r.test];gg=g.groupby(level=1).mean()
    np.testing.assert_allclose([g.mean(),gg.mean()],[r.mse_gain,r.group_equal_gain],atol=1e-9)
    assert int((gg>0).sum())==r.group_wins
ext=read('independent_predictions.csv')
np.testing.assert_allclose((ext.observed-ext.predicted)**2,ext.sqerr,atol=1e-9)
assert ext.n_train.ge(10).all()
for stem,groupcols,forestcol in [('local','model','Plot'),('forest_transfer','model','landscape_id')]:
    q=read(stem+'_predictions.csv'); assert q.prediction.between(0,1,inclusive='neither').all()
    ll=-(q.y*np.log(q.prediction)+(1-q.y)*np.log1p(-q.prediction))
    np.testing.assert_allclose(ll,q.loss,atol=1e-9)
    if stem=='local':
        assert q.n.sum()/q.model.nunique()==697
        t=q.groupby(['model','Plot']).loss.mean().unstack(0)
        for x in read('local_gains.csv').itertuples():
            g=t[x.base]-t[x.test];np.testing.assert_allclose(g.mean(),x.mean_gain,atol=1e-9);assert (g>0).sum()==x.wins
    else:
        t=q.groupby(['mode','model','landscape_id']).loss.mean().unstack('model')
        for x in read('forest_transfer_gains.csv').itertuples():
            g=(t.loc[x.mode,x.base]-t.loc[x.mode,x.test]);np.testing.assert_allclose(g.mean(),x.mean_gain,atol=1e-9);assert (g>0).sum()==x.wins
        assert q.groupby(['mode','model']).size().eq(25).all()
        for _,g in q.groupby('mode'):
            ss=[set(zip(h.landscape_id,h.key)) for _,h in g.groupby('model')];assert all(x==ss[0] for x in ss)
c=read('local_resource_coverage.csv')
assert c.total.sum()==1123 and c.matched.sum()==305
print('PASS: source coverage; exact independent diet identifiers (blank controls excluded); all matched study-equal portfolio means; held-group and local/forest support, scores and gains; source count conservation.')

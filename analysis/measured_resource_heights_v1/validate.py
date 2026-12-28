"""Independent audit of emitted tables/metrics, not a new fitted model."""
from pathlib import Path
import pandas as pd,numpy as np,json
p=Path(__file__).resolve().parent
s=json.loads((p/'summary.json').read_text())
def read(n):return pd.read_csv(p/n if (p/n).exists() else p/(n+".gz"))
f=read('png_fruit_height_by_elevation.csv')
assert f.n.sum()==618 and f.taxon.nunique()==90 and (f.min_m<=f.mid_mean_m).all() and (f.mid_mean_m<=f.max_m).all()
m=read('fruit_exact_links.csv')
assert not m.duplicated(['resource_source','accepted_key','taxon']).any()
b=read('fruit_bat_profiles.csv')
assert (b.n_matched<=b.documented_exact_fruit_taxa).all()
np.testing.assert_allclose(b.portfolio_coverage,b.n_matched/b.documented_exact_fruit_taxa)
assert set(m.groupby(['resource_source','accepted_key']).size().index)==set(b.set_index(['resource_source','accepted_key']).index)
ord=read('plot_order_counts.csv');assert ord.Total_individuals.sum()==1123 and len(ord)==40
orders=['Coleoptera','Diptera','Hymenoptera','Lepidoptera','Trichoptera']
assert (ord[orders].sum(axis=1)==ord.Total_individuals).all()
raw=read('paired_bat_passes.csv');assert raw.n.sum()==1301 and len(raw)==340
pp=read('local_predictions.csv')
assert not pp.duplicated(['cohort','epsilon','model','Plot','key']).any()
assert pp.prediction.between(0,1,inclusive='neither').all()
np.testing.assert_allclose(pp.y,pp.canopy/pp.n,atol=1e-10)
l=-pp.y*np.log(pp.prediction)-(1-pp.y)*np.log(1-pp.prediction)
np.testing.assert_allclose(l,pp.loss,atol=1e-9)
for _,g in pp.groupby(['cohort','epsilon']):
    keys=[set(zip(h.Plot,h.key)) for _,h in g.groupby('model')]
    assert all(k==keys[0] for k in keys)
ps=pp.groupby(['cohort','epsilon','model','Plot']).loss.mean()
sc=read('local_scores.csv').set_index(['cohort','epsilon','model'])
np.testing.assert_allclose(ps.groupby(level=[0,1,2]).mean().sort_index(),sc.loss.sort_index(),atol=1e-9)
for r in read('local_gains.csv').itertuples():
    g=ps.loc[(r.cohort,r.epsilon,r.base)]-ps.loc[(r.cohort,r.epsilon,r.test)]
    np.testing.assert_allclose(g.mean(),r.mean_gain,atol=1e-9)
    assert (g>0).sum()==r.plot_wins
c=read('afrobat_order_codes.csv').set_index('accepted_key')
q=read('trait_order_predictions.csv')
assert not q.duplicated(['block','model','bat']).any()
np.testing.assert_allclose(q[orders].sum(axis=1),1,atol=1e-10)
t=c.loc[q.bat,orders].to_numpy()+.5;t=t/t.sum(axis=1,keepdims=True)
np.testing.assert_allclose(-(t*np.log(q[orders].to_numpy())).sum(axis=1),q.loss,atol=1e-9)
for _,g in q.groupby('block'):
    assert all(set(h.bat)==set(g.bat) for _,h in g.groupby('model'))
    for row in g.itertuples():
        train=g[g.model.eq(row.model)&g.genus.ne(row.genus)].bat.nunique()
        assert train==row.train_n
for k,v in read('diet_permutations.csv').groupby('cohort'):
    assert v.identity.sum()==1
    ob=v.loc[v.identity,'gain'].item()
    np.testing.assert_allclose(ob,s['local'][k]['permutation_gain'],atol=1e-9)
    np.testing.assert_allclose((v.gain>=ob-1e-10).mean(),s['local'][k]['p_ge'],atol=1e-9)
d=read('digit_sensitivity_predictions.csv')
a=d.query("group=='genus' & epsilon==0.5 & model=='joint'").set_index('bat').loss
g=q.query("block=='digit' & model=='trait'").set_index('bat').loss
np.testing.assert_allclose(a.sort_index(),g.sort_index(),atol=1e-9)
print('PASS: fruit exact matching and intervals; trap/order and pass conservation; all held-plot supports, scores/wins; all held-genus supports and scores; exact profile permutations; independent digit sensitivity reproduces main model.')

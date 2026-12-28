from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
O=Path(__file__).resolve().parent;R=O.parents[1];P=O.parent/'nonfruit_original_tables_v1'
read=lambda s:pd.read_csv(O/s)
h=pd.read_csv(P/'eligible_expanded.csv.gz');q=read('eligible_completed.csv.gz')
pd.testing.assert_frame_equal(h.drop(columns=['t3','t5']),q.drop(columns=['t3','t5']))
mask=h.t3.notna()
pd.testing.assert_frame_equal(h.loc[mask,['t3','t5']],q.loc[mask,['t3','t5']])
x=q[q.t3.notna()&h.t3.isna()]
assert x.key.nunique()==6 and len(x)==28
assert x.n.sum()==286
v=read('measurement_totals.csv')
assert v[v.decision.eq('primary')].key.nunique()==6
assert v[v.decision.eq('primary')].shape[0]==11
assert not set(v[v.decision.eq('reject')].key)&set(x.key)
assert not set(v[v.decision.eq('uncertain')].key)&set(x.key)
a=read('target_audit.csv')
assert a.groupby('guild').agg(old=('old_complete','sum'),new=('new_complete','sum')).to_dict('index')=={'animal_glean':{'old':11,'new':13},'nectar':{'old':5,'new':9}}
# Exact independent numerical replay of previous size model.
c=read('coverage.csv');e=read('effects.csv');p=read('phylo.csv');m=read('matched_rows.csv.gz')
prior=pd.read_csv(P/'effects.csv').query("dataset=='restored' and sample=='available' and threshold==1 and weight=='counts' and model=='size'")
old=e.query("dataset=='old' and sample=='available' and threshold==1 and weight=='counts' and model=='size'")
check=prior.merge(old,on=['cohort','term'],suffixes=('_prior','_new'),validate='one_to_one')
assert len(check)>10
for k in ['beta','lo','hi','p']:
    np.testing.assert_allclose(check[k+'_prior'],check[k+'_new'],atol=1e-8,rtol=1e-8,equal_nan=True)
for row in c[c.fit].itertuples():
    keys=['dataset','cohort','model','threshold','weight','sample']
    sel=np.logical_and.reduce([m[k].eq(getattr(row,k)) for k in keys])
    mm=m[sel];assert len(mm)==row.rows and mm.key.nunique()==row.species and mm.forest.nunique()==row.forests and mm.n.sum()==row.captures
    assert (mm.lower_n+mm.upper_n==mm.n).all()
    ee=e[np.logical_and.reduce([e[k].eq(getattr(row,k)) for k in keys])]
    assert len(ee)>0
    if row.complete_deletions:assert ee[['lo','hi']].notna().all().all()
    else:assert ee[['lo','hi']].isna().all().all()
a1=e[e.primary&e.term.isin(['t3','t5'])]
assert len(a1)==2 and (a1.p_holm>=a1.p).all() and (a1.p_holm>.05).all()
assert set(a1.species)=={43} and set(a1.rows)=={134} and set(a1.forests)=={17}
for r in read('input_receipts.csv').itertuples():
    f=R/r.path;assert f.stat().st_size==r.bytes and hashlib.sha256(f.read_bytes()).hexdigest()==r.sha256
print('PASS: measured source overlay (6 new species), all capture outcomes/old traits unchanged; prior replay',len(check),'effects;',len(c),'model cells;',int(c.fit.sum()),'fits;',len(e),'effects;',len(p),'phylogenetic effects')

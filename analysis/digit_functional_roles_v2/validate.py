"""Post-fit validation (works with freshly generated CSVs or committed compressed CSVs)."""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
O=Path(__file__).resolve().parent;R=O.parents[1]
def read(name):
    f=O/(name+'.csv')
    return pd.read_csv(f if f.exists() else str(f)+'.gz')
i=read('input_receipts')
for r in i.itertuples():
    p=R/r.path;assert p.stat().st_size==r.bytes and hashlib.sha256(p.read_bytes()).hexdigest()==r.sha256,r.path
z=read('source_triplets');tr=read('traits')
assert len(z)==208 and z.accepted_key.nunique()==len(tr)==133 and 'artibeus_obscurus' not in set(tr.accepted_key)
assert not z[['accepted_key','source','specimen']].duplicated().any()
assert (z[['digit3_mm','digit5_mm','forearm_mm']]>0).all().all()
f=tr[tr.accepted_key.eq('artibeus_fimbriatus')]
if len(f): assert f[['peak','band']].isna().any(axis=1).all()
c=read('coverage');e=read('effects');n=read('nested');h=read('holdout')
p=c[c.primary];assert len(p)==6 and p.fit.sum()==4
assert ((p.loc[p.fit,'forests']>=4)&(p.loc[p.fit,'species']>=p.loc[p.fit,'terms']+3)&(p.loc[p.fit,'dims']>=p.loc[p.fit,'terms']+4)).all()
s=e[e.primary&e.term.str.split('@').str[0].isin(['d3','d5','peak','band'])]
assert len(s)==16 and s.p_holm.eq(1).all() and (s.lo<0).all() and (s.hi>0).all()
assert not c[c.dataset.eq('native_effort')].fit.any()
assert np.allclose(n.full_loss,n.rotation_loss,atol=1e-12,rtol=1e-7)
assert np.allclose(n.conditional_partial_R2,(n.reduced_loss-n.full_loss)/n.reduced_loss)
assert (n.conditional_partial_R2>=-1e-10).all()
b=e[(e.cohort=='capture_phyllo_broad')&(e.environment=='static')&(e.model=='full')&(e.subset=='all')].set_index('term')
assert b.loc['d3','lo']>0 and b.loc['d5','hi']<0 and b.loc['d3','species_delete_min']>0 and b.loc['d5','species_delete_max']<0
x=e[(e.cohort=='capture_phyllo_broad')&(e.model=='full')&(e.subset=='postfit_same_within_guild_rows')]
q=p[(p.cohort=='capture_phyllo')&(p.environment=='static')].iloc[0]
assert len(x)>0 and x.rows.eq(q.rows).all() and x.species.eq(q.species).all() and x.forests.eq(q.forests).all()
for (cohort,fold),g in h[h.model.ne('not_estimable')].groupby(['cohort','fold']):
    assert g.groupby('model').forest.nunique().nunique()==1 and not g[['forest','model']].duplicated().any()
# Same-row post-fit position/environment decomposition; exact primary context losses.
if (O/'matched_position_response.csv').exists():
    m=read('matched_position_response')
    assert len(m)==45 and m.rows.eq(74).all() and m.species.eq(15).all() and m.forests.eq(13).all()
    assert not m[['model','environment','drop']].duplicated().any()
    for e0 in ['upper30','lower']:
        rr=m[(m.model=='full')&(m.environment==e0)].set_index('drop').conditional_partial_R2
        nn=n[(n.primary)&(n.cohort=='capture_phyllo')&(n.environment==e0)].set_index('drop').conditional_partial_R2
        assert np.allclose(rr,nn.reindex(rr.index))
    print('PASS: exact matched position/context support and unchanged primary context loss fractions')
print('PASS: input hashes; complete triplets; missing traits; gates; primary multiplicity; exact ratio rotation; matched losses and support; common holdout folds')

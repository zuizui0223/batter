from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
O=Path(__file__).resolve().parent;R=O.parents[1]
p=pd.read_csv(O/'source_pairs.csv');t=pd.read_csv(O/'d5_traits.csv')
assert not p.duplicated(['accepted_key','source','specimen']).any()
assert len(p)==210 and p.accepted_key.nunique()==146
assert t.groupby('dataset').key.nunique().to_dict()=={'expanded':146,'no_rubio':133,'rubio':24,'triplet':133}
assert len(p[p.source.str.contains('Rubio')])==24
assert not p.source.str.contains('Roemer|Dietz|olddb|db:digits').any()
for k in ['artibeus_obscurus','artibeus_fimbriatus']:
    q=t[t.key.eq(k)]
    assert set(q.dataset)=={'expanded','rubio'} and q.v3.isna().all()
    assert q.loc[q.dataset.eq('rubio'),'v3partial'].notna().all()
r=t[t.dataset.eq('rubio')]
L=np.log(1.1)
assert np.allclose(np.exp(r.v5*L),np.exp(r.m5*L)+np.exp(r.p5*L))
def table(name):
    f=O/(name+'.csv');g=O/(name+'.csv.gz')
    if f.exists() and g.exists():
        import gzip
        assert f.read_bytes()==gzip.decompress(g.read_bytes())
    return pd.read_csv(f if f.exists() else g)
C=table('d5_coverage');E=table('d5_effects');D=table('d5_diagnostics')
ident=['dataset','cohort','model','sample','outcome','env']
assert not C.duplicated(ident).any()
assert not E.duplicated(ident+['term']).any()
assert set(map(tuple,C.loc[C.fit,ident].values))==set(map(tuple,E[ident].values))
assert set(map(tuple,C.loc[C.fit,ident].values))==set(map(tuple,D[ident].values))
assert len(C[C.primary])==2
assert len(E.loc[E.primary&E.term.str.split('@').str[0].eq('v5')])<=2
assert E.loc[~(E.primary&E.term.str.split('@').str[0].eq('v5')),'p_holm'].isna().all()
p0=E[E.p_holm.notna()];assert (p0.p_holm>=p0.p-1e-12).all()
ix=E.complete_deletions&E.converged
assert (E.loc[ix,'lo']<=E.loc[ix,'beta']).all() and (E.loc[ix,'hi']>=E.loc[ix,'beta']).all()
assert E.loc[~ix,'p'].isna().all()
assert (E.loc[ix,'p'].between(0,1)|E.loc[ix,'p'].isna()).all()
assert E.partial_R2.between(-1e-9,1+1e-9).all()
assert C[C.fit].forests.ge(4).all() and C[C.fit].species.ge(10).all()
for r in pd.read_csv(O/'input_receipts.csv').itertuples():
    f=R/r.path;assert f.stat().st_size==r.bytes and hashlib.sha256(f.read_bytes()).hexdigest()==r.sha256
M=table('d5_matched_rows')
for c in C[(C.sample=='same_within_rows')&C.fit].itertuples():
    z=M[(M.dataset==c.dataset)&(M.model==c.model)&(M.env==c.env)&(M.sample=='same_within_rows')]
    assert len(z)==c.rows
    w=C[(C.dataset==c.dataset)&(C.cohort=='within')&(C.model==c.model)&(C.env==c.env)&(C.sample=='available')]
    assert len(w)==1 and w.rows.iloc[0]==c.rows and w.species.iloc[0]==c.species
print(f'PASS: {len(C)} planned model rows; {C.fit.sum()} fits; {len(E)} coefficient rows; source receipts and exact Rubio component identity')

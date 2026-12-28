from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
O=Path(__file__).resolve().parent;R=O.parents[1]
a=pd.read_csv(O/'pair_audit.csv');q=pd.read_csv(O/'eligible_pairs.csv')
c=pd.read_csv(O/'coverage.csv');e=pd.read_csv(O/'effects.csv');m=pd.read_csv(O/'matched_rows.csv');p=pd.read_csv(O/'phylo.csv')
assert len(a.query("reason=='eligible'"))==532
assert len(q)==388 and q.forest.nunique()==18 and q.key.nunique()==80
assert (q.n==q.lower_n+q.upper_n).all() and (q.n>0).all()
assert np.allclose(q.offset,np.log(q.lower_e/q.upper_e))
assert np.allclose(q.lower_share,(q.lower_n/q.lower_e)/(q.lower_n/q.lower_e+q.upper_n/q.upper_e))
assert not q[['forest','source_id','panel','key']].duplicated().any()
keys=['cohort','model','threshold','weight','sample','dataset']
for v in c[c.fit].itertuples():
    z=m.copy()
    for k in keys:z=z[z[k]==getattr(v,k)]
    assert len(z)==v.rows and z.forest.nunique()==v.forests and z.key.nunique()==v.species
    assert z.n.sum()==v.captures and (z.n>=v.threshold).all()
    assert z.groupby('block').key.nunique().min()>=2
    assert (z.groupby('block')[['lower_n','upper_n']].sum()>0).all().all()
    assert not z[['block','key']].duplicated().any()
    assert z.n.lt(10).sum()==v.rare_rows
    if v.complete_deletions:
        ee=e.copy()
        for k in keys:ee=ee[ee[k]==getattr(v,k)]
        assert ee[['lo','hi','p']].notna().all().all()
for v in p.itertuples():
    test=c[(c.cohort==v.cohort)&(c.model==v.model)&(c.threshold==v.threshold)&(c.weight==v.weight)&(c.dataset==v.dataset)&(c['sample']=='same_phylo_rows')]
    assert len(test)==1 and int(test.rows.iloc[0])==v.phy_rows
    assert int(test.species.iloc[0])==v.phy_species and int(test.forests.iloc[0])==v.phy_forests
x=e[e.primary&e.term.isin(['t3','t5'])]
assert len(x)==2 and x.p_holm.notna().all()
for r in pd.read_csv(O/'input_receipts.csv').itertuples():
    f=R/r.path
    assert f.stat().st_size==r.bytes and hashlib.sha256(f.read_bytes()).hexdigest()==r.sha256,r.path
print('PASS: source receipts; 388 exact phyllostomid pairs; effort offset/share; all fitted-row counts, single-source identities, block support, thresholds; identical phylogeny row counts; Holm family.')

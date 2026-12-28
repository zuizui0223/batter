"""Validation of full-source restoration and reuse of prior exact-count endpoints."""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
O=Path(__file__).resolve().parent;R=O.parents[1]
def read(n):
    f=O/(n+'.csv')
    return pd.read_csv(f if f.exists() else O/(n+'.csv.gz'))
a=read('restored_table_audit');raw=read('original_tables');old=read('old_row_match');r=read('eligible_expanded')
c=read('coverage');e=read('effects');m=read('matched_rows');p=read('phylo')
assert len(a)==82 and a.is_added_to_db.sum()==45 and a.key.notna().sum()==81
assert a.groupby('forest').agg(n=('name_original','size'),lo=('lower_n','sum'),hi=('upper_n','sum')).to_dict('index')=={'BDFFP':{'n':51,'lo':539,'hi':397},'RioDoce':{'n':31,'lo':428,'hi':189}}
assert len(old)==37 and (old.old_lower==old.lower_n).all() and (old.old_upper==old.upper_n).all()
assert not r[['block0','key']].duplicated().any()
assert (r.n==r.lower_n+r.upper_n).all() and (r.n>0).all()
assert np.allclose(r.offset,np.log(r.lower_e/r.upper_e))
assert np.allclose(r.lower_share,(r.lower_n/r.lower_e)/(r.lower_n/r.lower_e+r.upper_n/r.upper_e))
assert len(a[a.is_added_to_db].dropna(subset=['t3','t5','mass']))==26
assert len(a[a.is_added_to_db & a.guild.ne('fruit')].dropna(subset=['t3','t5','mass']))==23
assert set(a[a.key.isna()].name_original)=={'Nyctinomops sp.'}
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
for v in p.itertuples():
    test=c[(c.cohort==v.cohort)&(c.model==v.model)&(c.threshold==v.threshold)&(c.weight==v.weight)&(c.dataset==v.dataset)&(c['sample']=='same_phylo_rows')]
    assert len(test)==1 and int(test.rows.iloc[0])==v.phy_rows
    assert int(test.species.iloc[0])==v.phy_species and int(test.forests.iloc[0])==v.phy_forests
# Check exact replay of #151 nonfruit family cohort prior, no change in upstream baseline.
previous=pd.read_csv(R/'analysis/rare_capture_digit_roles_v1/effects.csv')
z=previous[previous.primary].set_index('term')
now=e[(e.cohort=='phyllostomid_nonfruit')&(e.dataset=='old')&(e.model=='size')&(e.threshold==1)&(e['sample']=='available')].set_index('term')
assert np.allclose(z.beta.reindex(now.index),now.beta,atol=1e-9)
for x in read('input_receipts').itertuples():
    f=R/x.path
    assert f.stat().st_size==x.bytes and hashlib.sha256(f.read_bytes()).hexdigest()==x.sha256,x.path
assert len(e[e.primary&e.term.isin(['t3','t5'])])==2
print('PASS: both published table margins, 37 old rows exact, 45 restored rows, 81 resolved, 26 measured matches (23 nonfruit), no double-counts, effort arithmetic, fit denominators, phylogeny intersections, #151 replay and source receipts.')

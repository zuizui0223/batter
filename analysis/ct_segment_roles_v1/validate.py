from pathlib import Path
import hashlib,gzip
import numpy as np
import pandas as pd
from read_xdr import read_array
O=Path(__file__).resolve().parent;R=O.parents[1]
def table(n):
    f=O/(n+'.csv');g=O/(n+'.csv.gz')
    if f.exists() and g.exists():assert f.read_bytes()==gzip.decompress(g.read_bytes())
    return pd.read_csv(f if f.exists() else g)
source_hashes={'handwing_array_nov_08_2023.RData':'e7f32b5dc275fa5e28e1afafd345e2cf043ddadb','radius_array_nov_08_2023.RData':'3ec88c9015677fc37ded3e9ea23d9f226eaa7ae0','Bat_CT_process_list_Andrew_only_upload_copy.csv':'d5b3f67f9e1780ffcf469384b90486aca547721e','Radius_landmark_descriptions_21_07_2024.txt':'9a647dbf51aba9f8da0cb61ac86682b999220855'}
for name,sha in source_hashes.items():
    b=(O/'inputs'/name).read_bytes();assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()==sha
_,h,ds=read_array(O/'inputs/handwing_array_nov_08_2023.RData')
_,r,rs=read_array(O/'inputs/radius_array_nov_08_2023.RData')
z=table('ct_audit')
assert list(z.source_taxon)==ds[2]==rs[2]
assert len(z)==111 and z.eligible.sum()==71
assert np.allclose(z.d3,h[11,1,:]) and np.allclose(z.d5,h[17,1,:])
assert np.allclose(z.d3partial,h[10,1,:]) and np.allclose(z.p5,h[17,1,:]-h[15,1,:])
assert np.allclose(z.d3,z.m3+z.fI3+z.fII3+z.fIII3) and np.allclose(z.d5,z.m5+z.fI5+z.fII5)
assert np.allclose(z.radius,np.linalg.norm(r[0]-r[13],axis=0))
assert z[z.eligible].life_stage.eq('adult').all()
assert z[z.eligible].key.is_unique
t=table('ct_traits');assert t[t.dataset.eq('union_raw')].key.nunique()==92
t=table('total_traits');assert t.groupby('dataset').key.nunique().to_dict()=={'ct_total':71,'previous_total':133,'union_total':186}
assert len(table('ct_rubio_overlap'))==3 and len(table('total_source_overlap'))==18
ident=['dataset','cohort','model','sample','outcome','env']
models=fits=terms=0
for prefix in ['ct','total','interaction']:
    C=table(prefix+'_coverage');E=table(prefix+'_effects');D=table(prefix+'_diagnostics')
    assert not C.duplicated(ident).any() and not E.duplicated(ident+['term']).any()
    assert set(map(tuple,C[C.fit][ident].values))==set(map(tuple,E[ident].values))==set(map(tuple,D[ident].values))
    assert C[C.fit].forests.ge(4).all() and C[C.fit].species.ge(10).all()
    ix=E.complete_deletions&E.converged
    assert E.loc[~ix,'p'].isna().all()
    assert (E.loc[ix,'lo']<=E.loc[ix,'beta']).all() and (E.loc[ix,'hi']>=E.loc[ix,'beta']).all()
    assert E.partial_R2.between(-1e-9,1+1e-9).all()
    assert not C[C.model.str.startswith('native')].fit.any()
    models+=len(C);fits+=C.fit.sum();terms+=len(E)
    if prefix=='ct':
        assert len(C[C.primary])==1 and not C[C.primary].fit.any()
    # Matched full available and trimmed baseline contain same number of observations
    for q in C[C['sample'].eq('same_full_rows')].itertuples():
        f=C[(C.dataset==q.dataset)&(C.cohort==q.cohort)&(C.model=='full')&(C['sample']=='available')&(C.env==q.env)&(C.outcome==q.outcome)]
        assert len(f)==1 and f.rows.iloc[0]==q.rows and f.species.iloc[0]==q.species
for x in pd.read_csv(O/'input_receipts.csv').itertuples():
    p=R/x.path;assert p.stat().st_size==x.bytes and hashlib.sha256(p.read_bytes()).hexdigest()==x.sha256
assert (models,fits,terms)==(335,93,482)
print('PASS: source blob equality, 111 CT taxa, 71 eligible, 92 segment union, 186 total union, 335 model cells, 93 fits, 482 coefficients')

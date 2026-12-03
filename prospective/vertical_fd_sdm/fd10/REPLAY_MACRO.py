"""Reconstructed minimal FD10 reference macro replay, NOT the original executed file.
Untested after container expiry; validate against RESULT_RECEIPT.json.
Place beside FD2 and supply original source archives (see FD2 README).
"""
import sys, pathlib, hashlib, zipfile, io, importlib.util
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
P=pathlib.Path(__file__).resolve().parent
I=pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else pathlib.Path('/mnt/data')
fd2=P.parent/'fd2'
spec=importlib.util.spec_from_file_location('fd2',fd2/'run.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
t,r,e,tree,obs=m.load_inputs(I)
names,M,meta=m.membership(r,e,t,tree)
zpath=fd2/'results/relative_profiles_and_fd.npz'
assert hashlib.sha256(zpath.read_bytes()).hexdigest()=='db1f25474f132c47101b6a4359cac5e2562fd2f794a1b417bf1ce0bfdfe91edf'
z=np.load(zpath,allow_pickle=False);assert np.array_equal(names,z['species']);assert np.array_equal(meta.cell,z['cell'])
q=z['q'][list(z['scenario_names']).index('P3_reference')]
f0=np.log(t[m.COLS].to_numpy());f=(np.log(t.loc[names,m.COLS].to_numpy())-f0.mean(0))/f0.std(0)
p=I/'global-acoustic-traits-329.zip'
assert hashlib.sha256(p.read_bytes()).hexdigest()=='81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4'
with zipfile.ZipFile(p) as a:
    assert a.testzip() is None
    b=a.read('candidate_table.csv')
assert hashlib.sha256(b).hexdigest()=='69e15fab346a9c0b49aa7d9829763415a14cb5d1988b80b3223d4d9a3ae4fb74'
a=pd.read_csv(io.BytesIO(b))
a['name']=a.Species.str.strip().str.lower().str.replace(r'\s+','_',regex=True);a=a.set_index('name')
assert len(a)==329 and a.index.is_unique
cols=['PF','Band','Call  Dur']
match=np.isin(names,a.index);assert match.sum()==153
am=np.log(a[cols].to_numpy())
A=(np.log(a.loc[names[match],cols].to_numpy())-am.mean(0))/am.std(0)
F=f[match];C=M[:,match];k=C.sum(1)
ad=(M.sum(1)>=5)&(k>=5)&(k/M.sum(1)>=.5)
assert ad.sum()==4081 and C[ad].any(0).sum()==151
D1=cdist(F,F);D2=cdist(A,A);norm=lambda d:d[np.triu_indices(len(d),1)].mean()
q0=q[match];c=C[ad];out=meta.loc[ad].copy()
for name,d,x in [('flight',D1,F),('acoustic',D2,A),('integrated',(D1/norm(D1)+D2/norm(D2))/2,np.column_stack([F,A]))]:
    res=m.evaluate(c,q0,d,x)
    out[name]=res['fraction']
X=np.column_stack([np.ones(len(F)),F])
XF=np.column_stack([X,pd.get_dummies(a.loc[names[match],'Family'],drop_first=True,dtype=float).to_numpy()])
for name,x in [('residual_flight',X),('residual_family',XF)]:
    y=A-x@np.linalg.lstsq(x,A,rcond=None)[0]
    out[name]=m.evaluate(c,q0,cdist(y,y),y)['fraction']
print(out[['flight','acoustic','integrated','residual_flight','residual_family']].mean())
print('rho',spearmanr(out.flight,out.acoustic).statistic)
out.to_csv(P/'macro_reference_replay.csv',index=False)

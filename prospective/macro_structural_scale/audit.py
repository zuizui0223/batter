"""Independent pandas population-variance and covariance audit of V12."""
import hashlib,io,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
root=Path('/mnt/data');out=root/'macro_scale_v12'/'results'
def npz(f,m):
    with zipfile.ZipFile(root/f) as z:
        with np.load(io.BytesIO(z.read(m)),allow_pickle=False) as n:return {k:n[k].copy() for k in n.files}
E=npz('macro_native_environment_cache.zip','native_environment_cache.npz');M=npz('macro_membership.zip','macro_fd_v51b_membership.npz')
axes=['height','pavd','bio1','bio4','bio5','bio6','bio12','bio15','cover','logpai','abslat'];domains=axes+['climate','quantity']
a=pd.read_csv(out/'origin_partitions.csv.gz');b=pd.read_csv(out/'species_scale.csv');rr=json.load(open(out/'receipt.json'));ref=pd.read_csv(out/'region_reference.csv')
assert len(a)==5220 and len(b)==1305 and len(ref)==96
assert not a.duplicated(['design','species','region','scale_km','shift_r','shift_c']).any()
ni={s:i for i,s in enumerate(M['names'])};rg={s:i for i,s in enumerate(E['regions'])}
errs=[];residerrs=[];counts=0
# All primary/sensitivity origins, independent Welford groupby variance implementation.
for (design,sp,reg),rows in a.groupby(['design','species','region']):
    valid=(M['guard12' if design=='guard12' else 'guard24'][ni[sp]]==1)&(E['region']==rg[reg]);r=E['row'][valid];c=E['col'][valid];data=pd.DataFrame(E['values'][valid],columns=axes)
    for q in rows.itertuples():
        n=q.scale_km//12;key=[(r+q.shift_r)//n,(c+q.shift_c)//n];g=data.groupby(key);sizes=g.size()
        if design=='non_singleton96':
            k=g[axes[0]].transform('size').to_numpy()>1;d=data.loc[k];g=d.groupby([key[0][k],key[1][k]]);sizes=g.size()
        else:d=data
        total=d.var(ddof=0)*len(d);within=g.var(ddof=0).mul(sizes,axis=0).sum(0);f=(within/total).to_numpy()
        vals=np.array([getattr(q,k) for k in axes]);errs.append(float(np.max(np.abs(vals-f))))
        assert q.cells==len(d) and q.tiles==len(sizes) and q.singleton_tiles==int((sizes==1).sum())
        counts+=1
        # Independent covariance-projection calculation for first taxon per region/design and all origins.
        if q.scale_km==96 and sp==a.loc[(a.design==design)&(a.region==reg),'species'].min():
            z=d-g.transform('mean');x=z.drop(columns='pavd').to_numpy();y=z.pavd.to_numpy();std=np.sqrt((x*x).sum(0));x=x[:,std>1e-12]/std[std>1e-12];s=x.T@x;t=x.T@y
            v=float(1-(t@np.linalg.pinv(s,rcond=1e-12)@t)/(y@y));residerrs.append(abs(v-q.pavd_local_residual_fraction))
assert max(errs)<1e-10 and max(residerrs)<1e-9
# Independently calculate nested mean weights from counts rather than groupby means.
agg=[]
for (tag,scale),d in b.groupby(['design','scale_km']):
    n=d.groupby(['region','genus']).species.transform('size');g=d.groupby('region').genus.transform('nunique');w=1/(d.region.nunique()*g*n);assert abs(w.sum()-1)<1e-12
    s=rr['summaries'][f'{tag}_{scale}'];fields=domains+(['pavd_local_residual_fraction'] if scale==96 else [])
    for k in fields:agg.append(abs(float(w@d[k])-s['mean'][k]))
assert max(agg)<1e-12
# Full-region reference summaries independent reweight of all origins.
for scale,d in ref.groupby('scale_km'):
    assert len(d)==24
    for k in domains:agg.append(abs(float(d[k].mean())-rr['regional_full_forest_reference'][str(scale)][k]))
assert max(agg)<1e-12
receipt={'status':'PASS','origin_rows_independently_recomputed':counts,'maximum_fraction_abs_error':max(errs),'covariance_projection_checks':len(residerrs),'maximum_projection_abs_error':max(residerrs),'aggregate_checks':len(agg),'maximum_aggregate_abs_error':max(agg),'numpy':np.__version__,'pandas':pd.__version__}
(out/'audit.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt,indent=2))

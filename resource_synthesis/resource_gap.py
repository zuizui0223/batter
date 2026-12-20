"""Matched landscape association: forest vegetation proxy × species-pair shape/diet.
No transfer/prediction gate. Exploratory same-archive estimates."""
from pathlib import Path
import sys
import pandas as pd,numpy as np
from scipy.linalg import null_space,block_diag
from scipy.stats import t,spearmanr
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parent/'association_review'))
from review import d,db,names,K,reml
diet=['det_inv','det_vend','det_vect','det_vfish','det_vunk','det_scav','det_fruit','det_nect','det_seed','det_plantother']
g=pd.read_sql("select * from forest_environment_sources where source='gedi'",db)
assert not g.landscape_id.duplicated().any()
g=g[['landscape_id','foliage_centroid_m','low_0_10_fraction','pavd_integral','pavd_profile','support','source_blob','min_count']]
g=g.rename(columns={'foliage_centroid_m':'centroid'})
b=d[d.method.eq('capture')].merge(g,on='landscape_id',validate='many_to_one')
b=b[b.ratio.gt(0)&b[diet].notna().all(axis=1)].copy()
def pairs(b):
    out=[]
    for panel,h in b.groupby('panel_id'):
        if len(h)<3:continue
        h=h.sort_values('tree')
        assert not h.tree.duplicated().any()
        i,j=np.triu_indices(len(h),1);v=h[diet].values/100;den=(v[i]+v[j]).sum(1)
        both=den>0
        gap=np.abs(h.obs.values[i]-h.obs.values[j])/100
        shape=np.abs(np.log(h.ratio.values[i])-np.log(h.ratio.values[j]))
        food=np.abs(v[i]-v[j]).sum(1)/np.maximum(den,1e-9)
        for k in np.flatnonzero(both):
            out.append((panel,h.landscape_id.iloc[0],h.tree.iloc[i[k]],h.tree.iloc[j[k]],gap[k],shape[k],food[k],h.centroid.iloc[0],h.low_0_10_fraction.iloc[0],h.pavd_integral.iloc[0]))
    return pd.DataFrame(out,columns=['panel','forest','sp1','sp2','gap','shape','food','centroid','low_fraction','pavd'])
def fit(label,b,environment,interaction=True):
    h=pairs(b); h['pair']=h.sp1+'|'+h.sp2
    if h.forest.nunique()<4:return []
    for col in ['shape','food']:
        # within-analysis SD of unique species pairs, not frequency of repeated forest observations
        v=h.drop_duplicates('pair')[col];h[col+'_z']=(h[col]-v.mean())/v.std()
    ve=h.drop_duplicates('forest')[environment]
    h['env_z']=(h[environment]-ve.mean())/ve.std()
    h['shape_env']=h.shape_z*h.env_z; h['food_env']=h.food_z*h.env_z
    cols=['shape_z','food_z']+(['shape_env','food_env'] if interaction else [])
    Q=block_diag(*[null_space(np.ones((1,len(x)))).T for _,x in h.groupby('panel',sort=False)])
    Z0=np.eye(len(names))[names.get_indexer(h.sp1)]+np.eye(len(names))[names.get_indexer(h.sp2)]
    Z=Q@Z0; J=Q@pd.get_dummies(h.pair,dtype=float).values
    Fs=pd.get_dummies(h.forest,dtype=float).values
    F=np.column_stack([Q@(Fs*h[c].values[:,None]) for c in ['shape_z','food_z']])
    be,se,vs,e=reml(Q@h[cols].values,Q@h.gap.values,[Z@K@Z.T,Z@Z.T,J@J.T,F@F.T])
    n=h.forest.nunique();crit=t.ppf(.975,n-1)
    return [dict(subset=label,environment=environment,interaction=interaction,term=c,comparisons=len(h),unique_pairs=h.pair.nunique(),species=len(set(h.sp1)|set(h.sp2)),forests=n,panels=h.panel.nunique(),beta=bi,lo=bi-crit*si,hi=bi+crit*si,p=2*t.sf(abs(bi/si),n-1),phylo_var=vs[0],species_var=vs[1],pair_var=vs[2],forest_slope_var=vs[3],residual=e) for c,bi,si in zip(cols,be,se)]
h=pairs(b);h.to_csv(p/'matched_pairs.csv',index=False)
# forest summary averages panel means, no pair-count pseudo-replication
fs=h.groupby(['forest','panel']).agg(gap=('gap','mean'),n_pairs=('gap','size'),centroid=('centroid','first'),low_fraction=('low_fraction','first'),pavd=('pavd','first')).reset_index()
fs=fs.groupby('forest').agg(gap=('gap','mean'),pairs=('n_pairs','sum'),panels=('panel','nunique'),centroid=('centroid','first'),low_fraction=('low_fraction','first'),pavd=('pavd','first')).reset_index()
fs.to_csv(p/'forest_summary.csv',index=False)
desc=[]
for e in ['centroid','low_fraction','pavd']:
    a=spearmanr(fs.gap,fs[e]); desc.append(dict(environment=e,forests=len(fs),rho=a.statistic,p_naive=a.pvalue))
pd.DataFrame(desc).to_csv(p/'forest_summary_correlations.csv',index=False)
results=[]
for label,x in [('all',b),('n10',b[b.count_total>=10]),('strict',b[~b.landscape_id.isin(['Pinkaiti','Catuaba','Tolima','PedrasGrandes'])])]:
    for e in ['centroid','low_fraction','pavd']:
        results.extend(fit(label,x,e))
    results.extend(fit(label,x,'centroid',False))
    pd.DataFrame(results).to_csv(p/'resource_gap_associations.csv',index=False)
    print('completed',label,flush=True)
print(pd.DataFrame(results)[['subset','environment','interaction','term','comparisons','forests','beta','lo','hi']].round(3).to_string(index=False))
print(pd.DataFrame(desc).round(3))
# Leave-one-forest sensitivity of the association (not a prediction benchmark).
deletions=[]
for f in sorted(b.landscape_id.unique()):
    deletions.extend(fit('omit_'+f,b[b.landscape_id!=f],'centroid'))
pd.DataFrame(deletions).to_csv(p/'forest_deletion.csv',index=False)

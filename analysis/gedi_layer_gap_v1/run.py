"""Matched forest-level GEDI interaction comparison (exploratory), see PLAN."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
O=Path(__file__).resolve().parent;R=O.parents[1];D=R/'database/tables';A=R/'analysis'
F=['finger','peak','band','mass']
E=['upper30','lower','middle','upper','pgap','trough','heterogeneity'];L=[f'd{i*5}' for i in range(6)]
env=pd.read_csv(O/'environment.csv').query('eligible')
sc=pd.read_csv(O/'environment_scale.csv',index_col=0)
env[E+L]=(env[E+L]-sc['mean'])/sc.sd
# Reconstruct binary capture as PR123/124, using direct overlays only.
def read(n):return pd.read_csv(D/(n+'.csv.gz'),low_memory=False)
T=read('traits').set_index('accepted_key');S=read('species').set_index('accepted_key')
B=read('trait_basis').query("trait=='digit3_over_digit5'").set_index('accepted_key').basis
U=pd.DataFrame({'finger':T.digit3_over_digit5.where(B.isin(['used in the synthesis','measured digits','one adult CT specimen'])),'peak':T.peak_frequency_khz,'band':T.call_bandwidth_khz,'mass':T.mass_g}).where(lambda x:x>0)
for v in pd.read_csv(A/'trait_completion_v1/trait_overlay.csv').query("tier=='direct'").itertuples():U.loc[v.key,v.trait]=v.value
s=pd.read_csv(A/'niche_three_traits_v1/scaling.csv',index_col=0)
U=(np.log(U)-s.mean_log)/s.sd_log
U.loc[S.family.reindex(U.index).eq('Pteropodidae'),['peak','band']]=np.nan
a=read('forest_species')
a=a[~a.landscape_id.isin(['Greensboro','Morro_do_Elefante'])&~a.panel.str.contains('A[+]:erasmy|A:Madre_Selva_2012')&a.value_kind.str.startswith('share')&a.method.eq('capture')]
a=a.groupby(['method','landscape_id','panel','accepted_key']).agg(center=('upper_share','mean'),n=('records','sum')).reset_index().rename(columns={'landscape_id':'forest','accepted_key':'key'})
a=a[a.center.between(0,1)&(a.n>=10)].join(U,on='key');a['block']=a.method+'|'+a.forest+'|'+a.panel
# Parent binary gate required >=4 complete species per panel before GEDI matching.
d=pd.read_csv(A/'niche_center_shape_v2/profiles.csv').query("method=='capture'").drop(columns=['upper30_z'])
d['block']=d.method+'|'+d.forest+'|'+d.source+'|'+d.panel.astype(str)
def filter_blocks(q,k):
    return q[q.groupby('block').key.transform('size')>=k]
def prune(q):
    while True:
        n=len(q);q=filter_blocks(q,2);q=q[q.groupby('key').forest.transform('nunique')>=2]
        if n==len(q):return q.copy()
def fit(q,y,cols):
    if len(q)<3:return None
    w=1/np.sqrt(q.groupby('forest').key.transform('size').to_numpy())
    block=pd.get_dummies(q.block,dtype=float);sp=pd.get_dummies(q.key,dtype=float)
    A=np.c_[block,sp]*w[:,None];Y=q[y].to_numpy()*w;X=q[cols].to_numpy()*w[:,None]
    r=Y-A@np.linalg.lstsq(A,Y,rcond=None)[0];Z=X-A@np.linalg.lstsq(A,X,rcond=None)[0]
    if len(cols):
        if np.linalg.matrix_rank(Z,tol=1e-9)<len(cols):return None
        b=np.linalg.lstsq(Z,r,rcond=None)[0]
    else:b=np.array([])
    c=np.linalg.lstsq(A,Y-X@b,rcond=None)[0]
    return b,pd.Series(c[block.shape[1]:],index=sp.columns)
def split(q,f):
    tr=prune(q[q.forest!=f])
    te=q[(q.forest==f)&q.key.isin(tr.key)].copy()
    # Only contrast taxa connected through at least one training-panel network.
    parent={k:k for k in tr.key.unique()}
    def find(k):
        while parent[k]!=k:k=parent[k]
        return k
    for _,h in tr.groupby('block'):
        kk=list(h.key)
        for k in kk[1:]:parent[find(k)]=find(kk[0])
    te['testblock']=te.block+'|'+te.key.map(lambda k:find(k) if k in parent else '')
    te=te[te.groupby('testblock').key.transform('size')>=2]
    return tr,te
def predict(tr,te,y,cols):
    v=fit(tr,y,cols)
    if v is None or len(te)<2:return np.nan
    b,s=v; p=te.key.map(s)+te[cols].to_numpy()@b
    p-=p.groupby(te.testblock).transform('mean')
    z=te[y]-te.groupby('testblock')[y].transform('mean')
    return float(np.mean((z-p)**2))
def terms(traits,metrics):
    return [f'{c}:{e}' for e in metrics for c in traits]
def jk(q,y,cols,b):
    se=[];rr=[]
    for dim in ['forest','key']:
        vv=[]
        for v in q[dim].unique():
            s=fit(prune(q[q[dim]!=v]),y,cols)
            if s is not None:vv.append(s[0])
        n=q[dim].nunique()
        if len(vv)==n and n>=3:
            z=np.array(vv);se.append(np.sqrt((n-1)/n*((z-z.mean(0))**2).sum(0)))
        else:se.append(np.full(len(cols),np.nan))
        rr.append(np.array(vv) if vv else np.full((1,len(cols)),np.nan))
    ci=t.ppf(.975,min(q.forest.nunique(),q.key.nunique())-1)*np.maximum(*se)
    return ci,rr[0]
def ecv(q,y,models):
    rows=[]
    for f in sorted(q.forest.unique()):
        tr,te=split(q,f)
        if len(te)<2:continue
        for m,c in models.items():
            v=predict(tr,te,y,c)
            if np.isfinite(v):rows.append([f,m,len(te),v])
    return rows
def nested(q,y,traits,metrics):
    rows=[]
    for f in sorted(q.forest.unique()):
        tr,te=split(q,f)
        if len(te)<2 or tr.forest.nunique()<4:continue
        mods={m:terms(traits,[m]) for m in metrics}
        v=pd.DataFrame(ecv(tr,y,mods),columns=['forest','model','rows','mse'])
        if not len(v):continue
        v=v[v.groupby('forest').model.transform('nunique')==len(mods)]
        if v.forest.nunique()<3:continue
        best=v.groupby('model').mse.mean().sort_values().index[0]
        p=predict(tr,te,y,mods[best]);b=predict(tr,te,y,[])
        u=predict(tr,te,y,mods['upper30']) if 'upper30' in mods else np.nan
        if np.isfinite(p) and np.isfinite(b):rows.append([f,best,v.forest.nunique(),len(te),p,b,u])
    return rows
C=[];B=[];H=[];N=[]
sets={'binary':(a,['center']),'multi':(d,['center','width','spread'])}
for sample,(h,ys) in sets.items():
 for spec,traits in [('peak_mass',['peak','mass']),('joint',F)]:
  h0=h.dropna(subset=traits+ys)
  if sample=='binary':h0=filter_blocks(h0,4)
  for sub,hh in [('all',h0),('no_BDFFP',h0[h0.forest.ne('BDFFP')]),('no_Pakitza_Pedras',h0[~h0.forest.isin(['Pakitza','PedrasGrandes'])])]+([('effort',h0[h0.basis.isin(['db_effort','simultaneous_equal_design','published_effort'])])] if sample=='multi' else []):
   for support in (['primary','near','highQ','early'] if sub=='all' else ['primary']):
    metrics=E if support=='primary' else E[1:]
    q=prune(hh.merge(env[env.support.eq(support)][['forest']+metrics+L],on='forest').dropna(subset=metrics+L))
    for c in traits:
        for e in metrics+L:q[f'{c}:{e}']=q[c]*q[e]
    C.append([sample,spec,sub,support,len(q),q.forest.nunique(),q.key.nunique(),'|'.join(sorted(q.forest.unique()))])
    if q.forest.nunique()<3 or q.key.nunique()<5:continue
    single={m:terms(traits,[m]) for m in metrics}
    mods={'species_only':[],**single}
    if support=='primary':mods['upper30_trough']=terms(traits,['upper30','trough'])
    for y in ys:
        for m,c in {**mods,**{k:terms(traits,[k]) for k in L}}.items():
            if not c:continue
            sol=fit(q,y,c)
            if sol is None:continue
            b=sol[0]
            # only expensive deletion checks for primary main models
            if support=='primary' and m in mods:ci,j=jk(q,y,c,b)
            else:ci=np.full(len(c),np.nan);j=np.full((1,len(c)),np.nan)
            for i,k in enumerate(c):
                B.append([sample,spec,sub,support,y,m,k,b[i],b[i]-ci[i],b[i]+ci[i],np.nanmin(j[:,i]) if np.isfinite(j[:,i]).any() else np.nan,np.nanmax(j[:,i]) if np.isfinite(j[:,i]).any() else np.nan])
        for f,m,n,v in ecv(q,y,mods):H.append([sample,spec,sub,support,y,f,m,n,v])
        if sub=='all' and support=='primary':
            for row in nested(q,y,traits,metrics):N.append([sample,spec,y,*row])
def save(data,cols,n):
    p=pd.DataFrame(data,columns=cols);p.to_csv(O/(n+'.csv'),index=False);return p
save(C,['sample','spec','subset','support','rows','forests','species','forest_names'],'coverage')
save(B,['sample','spec','subset','support','outcome','model','term','coef','lo','hi','delete_min','delete_max'],'effects')
v=save(H,['sample','spec','subset','support','outcome','forest','model','rows','mse'],'holdout')
g=['sample','spec','subset','support','outcome']
# paired comparison of every model to species-only, plus separate all-single-model common-fold benchmark
b=v[v.model=='species_only'].drop(columns='model').rename(columns={'mse':'baseline'})
w=v.merge(b[g+['forest','baseline']],on=g+['forest'])
w.groupby(g+['model']).agg(folds=('forest','nunique'),mse=('mse','mean'),base=('baseline','mean')).reset_index().to_csv(O/'holdout_summary.csv',index=False)
x=v[~v.model.eq('upper30_trough')].copy()
x=x[x.groupby(g+['forest']).model.transform('nunique').eq(np.where(x.support.eq('primary'),8,7))]
x.groupby(g+['model']).agg(folds=('forest','nunique'),mse=('mse','mean')).reset_index().to_csv(O/'common_fold_summary.csv',index=False)
save(N,['sample','spec','outcome','forest','selected','inner_folds','rows','mse','baseline','upper30'],'nested_holdout')

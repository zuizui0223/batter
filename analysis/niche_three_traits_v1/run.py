"""Joint trait tests on canonical corrected DB. See PLAN.md."""
from pathlib import Path
import sys,json
import numpy as np,pandas as pd
from scipy.stats import t
O=Path(__file__).resolve().parent; R=O.parents[1]; DB=R/'database/tables'
sys.path.insert(0,str(R/'database/build')); from patch_bdffp import apply_bdffp
F=['finger','peak','band','mass']; I=[x+':upper30' for x in F]
def read(x):return pd.read_csv(DB/(x+'.csv.gz'),low_memory=False)
T=read('traits').set_index('accepted_key'); S=read('species').set_index('accepted_key')
B=read('trait_basis').query("trait=='digit3_over_digit5'").set_index('accepted_key').basis
U=pd.DataFrame(index=T.index)
U['finger']=np.log(T.digit3_over_digit5.where(T.digit3_over_digit5>0).where(B.isin(['used in the synthesis','measured digits','one adult CT specimen'])))
for c,j in [('peak','peak_frequency_khz'),('band','call_bandwidth_khz'),('mass','mass_g')]:U[c]=np.log(T[j].where(T[j]>0))
M=U[F].dropna().mean();SD=U[F].dropna().std();U[F]=(U[F]-M)/SD
U['family']=S.family;U['genus']=S.genus
pd.DataFrame({'mean_log':M,'sd_log':SD}).to_csv(O/'scaling.csv')
raw=read('layer_records'); corrected=apply_bdffp(raw);pd.testing.assert_frame_equal(raw,corrected,check_dtype=False)
raw=corrected[(corrected.primary_representation==1)&corrected.method.isin(['capture','acoustic','detection'])&(corrected.n_layers>=3)&corrected.accepted_key.notna()]
rows=[]
for idx,g in raw.groupby(['method','landscape_id','source_id','panel','accepted_key'],dropna=False):
    method,forest,source,panel,key=idx;L=int(g.n_layers.max())
    if g.n_layers.nunique()!=1 or len(g)!=L or set(g.layer_rank)!=set(range(L)) or g['count'].isna().any() or (g['count']<0).any() or g['count'].sum()<10:continue
    g=g.sort_values('layer_rank');n=g['count'].values.astype(float)
    eff=g.effort.notna().all() and (g.effort>0).all() and g.effort_unit.nunique()==1
    if not eff and g.effort.notna().any():continue
    e=g.effort.to_numpy() if eff else np.ones(L);basis='db_effort' if eff else 'missing'
    if source=='B:san_rafael_4':basis='simultaneous_equal_design'
    if source=='A2:southern_three_layers:Paranapiacaba':e=np.full(3,6300.);basis='published_effort'
    if source=='A2:southern_three_layers:PedrasGrandes':e=np.array([26910.,26460.,26460.]);basis='published_nonconcurrent'
    q=n/e;q/=q.sum();z=np.linspace(0,1,L);mu=q@z;va=q@((z-mu)**2)
    rows.append(dict(method=method,forest=forest,source=source,panel=panel,key=key,L=L,n=n.sum(),basis=basis,center=mu,width=np.sqrt(va),shape=va/(mu*(1-mu)) if 1e-9<mu<1-1e-9 else np.nan,counts=json.dumps(n.tolist()),efforts=json.dumps(e.tolist())))
d=pd.DataFrame(rows).join(U,on='key');d['block']=d.method+'|'+d.forest+'|'+d.source+'|'+d.panel.astype(str)
d.to_csv(O/'multilayer_profiles.csv',index=False)
a=read('forest_species');a=a[~a.landscape_id.isin(['Greensboro','Morro_do_Elefante'])&~a.panel.str.contains('A[+]:erasmy|A:Madre_Selva_2012')&a.value_kind.str.startswith('share')&a.method.isin(['capture','acoustic'])]
a=a.groupby(['method','landscape_id','panel','accepted_key']).agg(center=('upper_share','mean'),n=('records','sum')).reset_index().rename(columns={'landscape_id':'forest','accepted_key':'key'})
a=a[a.center.between(0,1)&(a.n>=10)].join(U,on='key');a['block']=a.method+'|'+a.forest+'|'+a.panel
env=pd.read_csv(O.parent/'gedi_multilayer_expansion_v1/environment_combined.csv')[['forest','upper30_z']].rename(columns={'upper30_z':'upper30'})
assert not env.forest.duplicated().any()
def prune(h,y,repeat=False,k=4):
    h=h.dropna(subset=F+[y]).copy()
    while True:
        n=len(h);h=h[h.groupby('block').key.transform('size')>=k]
        if repeat:h=h[h.groupby('key').forest.transform('nunique')>=2]
        if len(h)==n:return h.copy()
def within(h,cols,y):
    w=1/np.sqrt(h.groupby('forest').key.transform('size').to_numpy())
    q=h[cols+[y]]-h.groupby('block')[cols+[y]].transform('mean')
    return q[cols].to_numpy()*w[:,None],q[y].to_numpy()*w
def fit(h,cols,y):
    x,z=within(h,cols,y)
    if len(x)<=len(cols) or np.linalg.matrix_rank(x)<len(cols):return None
    return np.linalg.lstsq(x,z,rcond=None)[0]
def jk(h,cols,y,b):
    se=[]
    for c in ['forest','key']:
        vals=[]
        for u in h[c].unique():
            q=h[h[c]!=u];q=q[q.groupby('block').key.transform('size')>=2];v=fit(q,cols,y)
            if v is None:break
            vals.append(v)
        if len(vals)!=h[c].nunique() or len(vals)<3:se.append(np.full(len(cols),np.nan));continue
        v=np.array(vals);se.append(np.sqrt((len(v)-1)/len(v)*((v-v.mean(0))**2).sum(0)))
    ci=t.ppf(.975,min(h.forest.nunique(),h.key.nunique())-1)*np.maximum(*se)
    return b-ci,b+ci
def envfit(h,y,terms):
    w=1/np.sqrt(h.groupby('forest').key.transform('size').to_numpy())
    keys=sorted(h.key.unique())
    c=pd.get_dummies(h.block,dtype=float).to_numpy()
    s=pd.get_dummies(h.key,dtype=float).reindex(columns=keys).to_numpy()
    A=np.c_[c,s]*w[:,None];Y=h[y].to_numpy()*w
    X=h[terms].to_numpy()*w[:,None]
    yy=Y-A@np.linalg.lstsq(A,Y,rcond=None)[0]
    if terms:
        xx=X-A@np.linalg.lstsq(A,X,rcond=None)[0]
        if np.linalg.matrix_rank(xx,tol=1e-9)<len(terms):return None
        b=np.linalg.lstsq(xx,yy,rcond=None)[0]
    else:b=np.empty(0)
    coef=np.linalg.lstsq(A,Y-X@b,rcond=None)[0]
    return b,pd.Series(coef[c.shape[1]:],index=keys)
cov=[];eff=[];cv=[];ecov=[];ee=[];ecv=[]
known=['db_effort','simultaneous_equal_design','published_effort']
sets={'binary_'+m:a[a.method==m] for m in ['capture','acoustic']}
for m in ['capture','acoustic','detection']:
    h=d[d.method==m]
    sets['multi_'+m+'_effort']=h[h.basis.isin(known)]
    sets['multi_'+m+'_all']=h
for sample,h0 in sets.items():
    for y in (['center'] if sample.startswith('binary') else ['center','shape','width']):
        h=prune(h0,y)
        cov.append([sample,y,len(h),h.forest.nunique(),h.key.nunique(),h.block.nunique(),h[h.forest=='BDFFP'].shape[0],h[h.groupby('key').forest.transform('nunique')>=2].key.nunique()])
        if h.forest.nunique()<4 or h.key.nunique()<12:continue
        for spec,q,terms in [('joint',h,F),('family',h.assign(block=h.block+'|'+h.family),F),('center_conditional',h.assign(center2=h.center**2),F+['center','center2'])]:
            if spec=='center_conditional' and y=='center':continue
            q=q[q.groupby('block').key.transform('size')>=2]
            if q.forest.nunique()<4 or q.key.nunique()<12:continue
            b=fit(q,terms,y)
            if b is None:continue
            lo,hi=jk(q,terms,y,b)
            for j,c in enumerate(terms):eff.append([sample,y,spec,c,len(q),q.forest.nunique(),q.key.nunique(),b[j],lo[j],hi[j]])
        models={'joint':F,'mass':['mass'],**{'drop_'+c:[x for x in F if x!=c] for c in F[:3]}}
        for f in sorted(h.forest.unique()):
            tr=h[h.forest!=f];te=h[h.forest==f]
            fits={m:fit(tr,cols,y) for m,cols in models.items()}
            if any(b is None for b in fits.values()):continue
            for m,cols in models.items():
                x,z=within(te,cols,y);cv.append([sample,y,f,m,len(te),float(np.sum((z-x@fits[m])**2)),float(np.sum(z*z))])
        # environment stage below also executes for eligible center/width base panels
        r=prune(h.merge(env,on='forest'),y,True,2)
        for c,i in zip(F,I):r[i]=r[c]*r.upper30
        passed=r.forest.nunique()>=5 and r.key.nunique()>=12
        sol=envfit(r,y,I) if passed else None
        ecov.append([sample,y,len(r),r.forest.nunique(),r.key.nunique(),r.block.nunique(),bool(sol is not None),'|'.join(sorted(r.forest.unique()))])
        if sol is None:continue
        b=sol[0];jkvals=[]
        for f in r.forest.unique():
            q=prune(r[r.forest!=f],y,True,2);v=envfit(q,y,I) if len(q) else None
            if v is not None:jkvals.append(v[0])
        if len(jkvals)==r.forest.nunique():
            v=np.array(jkvals);ci=t.ppf(.975,len(v)-1)*np.sqrt((len(v)-1)/len(v)*((v-v.mean(0))**2).sum(0))
        else:ci=np.full(len(I),np.nan)
        for j,c in enumerate(I):ee.append([sample,y,c,b[j],b[j]-ci[j],b[j]+ci[j]])
        mods={'species_only':[],'joint':I,**{'drop_'+c:[x for x in I if x!=c+':upper30'] for c in F[:3]}}
        for f in sorted(r.forest.unique()):
            tr=prune(r[r.forest!=f],y,True,2);te=r[(r.forest==f)&r.key.isin(tr.key)]
            te=te[te.groupby('block').key.transform('size')>=2]
            if len(te)<2 or not len(tr):continue
            fits={m:envfit(tr,y,terms) for m,terms in mods.items()}
            if any(v is None for v in fits.values()):continue
            for m,terms in mods.items():
                b,s=fits[m];pred=te.key.map(s).to_numpy()+te[terms].to_numpy()@b
                pred=pd.Series(pred,index=te.index);pred-=pred.groupby(te.block).transform('mean')
                z=te[y]-te.groupby('block')[y].transform('mean')
                ecv.append([sample,y,f,m,len(te),float(np.mean((z-pred)**2))])
def save(rows,cols,name):
    q=pd.DataFrame(rows,columns=cols);q.to_csv(O/(name+'.csv'),index=False);return q
save(cov,['sample','outcome','rows','forests','species','panels','bdffp_rows','repeat_species'],'coverage')
save(eff,['sample','outcome','spec','term','rows','forests','species','beta','lo','hi'],'effects')
v=save(cv,['sample','outcome','forest','model','rows','mse','zero'],'holdout')
v.groupby(['sample','outcome','model']).agg(folds=('forest','nunique'),mse=('mse','mean'),zero=('zero','mean')).reset_index().to_csv(O/'holdout_summary.csv',index=False)
save(ecov,['sample','outcome','rows','forests','repeat_species','panels','pass','forest_names'],'environment_coverage')
save(ee,['sample','outcome','term','beta','lo','hi'],'environment_effects')
v=save(ecv,['sample','outcome','forest','model','rows','mse'],'environment_holdout')
v.groupby(['sample','outcome','model']).agg(folds=('forest','nunique'),mse=('mse','mean')).reset_index().to_csv(O/'environment_holdout_summary.csv',index=False)
# Post-fit sensitivities explicitly marked in PLAN.md.
from scipy.linalg import null_space,cho_factor,cho_solve
from scipy.optimize import minimize
phy=np.load(O.parent/'voice_bone_v1/inputs/phylogeny_mean20.npz',allow_pickle=True)
names=list(phy['names']);K=phy['K'];look={x:x for x in names}
for row in pd.read_csv(O.parent/'new_sources_v1/inputs/keys.csv').itertuples():
    if row.taxon_key in names and row.accepted_key not in look:look[row.accepted_key]=row.taxon_key
pr=[]
for sample,h0 in sets.items():
    for y in (['center'] if sample.startswith('binary') else ['center','shape','width']):
        h=prune(h0[h0.key.isin(look)],y)
        keys=sorted(h.key.unique());ii=[names.index(look[k]) for k in keys]
        if h.forest.nunique()<4 or len(keys)<12 or len(ii)!=len(set(ii)):continue
        Q=null_space(pd.get_dummies(h.block,dtype=float).to_numpy().T).T
        V=Q@pd.get_dummies(h.key,dtype=float).reindex(columns=keys).to_numpy()
        X=Q@h[F].to_numpy();Y=Q@h[y].to_numpy()
        if np.linalg.matrix_rank(X)<len(F) or len(Y)<=len(F)+3:continue
        H=np.array([V@V.T,V@K[np.ix_(ii,ii)]@V.T]);Z=null_space(X.T);r=Z.T@Y;G=np.array([Z.T@v@Z for v in H])
        def obj(z):
            C=cho_factor(np.eye(len(r))+np.tensordot(z,G,axes=1));return 2*np.log(np.diag(C[0])).sum()+len(r)*np.log(max(r@cho_solve(C,r)/len(r),1e-15))
        opt=minimize(obj,[.25,.25],bounds=[(0,10000)]*2,method='L-BFGS-B')
        C=cho_factor(np.eye(len(Y))+np.tensordot(opt.x,H,axes=1));W=cho_solve(C,X);inv=np.linalg.inv(X.T@W);b=inv@W.T@Y;e=Y-X@b;ss=e@cho_solve(C,e)/(len(Y)-len(F));ci=t.ppf(.975,h.forest.nunique()-1)*np.sqrt(np.diag(inv)*ss)
        for j,c in enumerate(F):pr.append([sample,y,c,len(h),h.forest.nunique(),len(keys),b[j],b[j]-ci[j],b[j]+ci[j],bool(opt.success)])
save(pr,['sample','outcome','term','rows','forests','species','beta','lo','hi','converged'],'phylo_sensitivity')
sr=[]
for sample in ['binary_capture','multi_capture_all']:
    for y in (['center'] if sample=='binary_capture' else ['center','shape','width']):
        h=prune(sets[sample],y)
        for label,exclude in [('without_BDFFP',['BDFFP']),('without_Pedras',['PedrasGrandes']),('without_BDFFP_Pedras_Pakitza',['BDFFP','PedrasGrandes','Pakitza'])]:
            q=prune(h[~h.forest.isin(exclude)],y);b=fit(q,F,y) if q.forest.nunique()>=4 and q.key.nunique()>=12 else None
            for j,c in enumerate(F):sr.append([sample,y,label,'trait',c,len(q),q.forest.nunique(),q.key.nunique(),b[j] if b is not None else np.nan])
            r=prune(q.merge(env,on='forest'),y,True,2)
            for c,i in zip(F,I):r[i]=r[c]*r.upper30
            v=envfit(r,y,I) if r.forest.nunique()>=5 and r.key.nunique()>=12 else None
            for j,c in enumerate(I):sr.append([sample,y,label,'interaction',c,len(r),r.forest.nunique(),r.key.nunique(),v[0][j] if v is not None else np.nan])
save(sr,['sample','outcome','subset','model','term','rows','forests','species','beta'],'source_sensitivity')

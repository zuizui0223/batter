"""Landscape-wide transfer tests with exact paired effort data and GEDI gradient."""
from pathlib import Path
import hashlib, itertools
import numpy as np
import pandas as pd
from scipy.stats import t
O=Path(__file__).resolve().parent;R=O.parents[1];inputs=[]
def load(path):
    f=R/path;inputs.append(f);return pd.read_csv(f,low_memory=False)
def read(x):return load('database/tables/'+x+'.csv.gz')
G=['fruit','aerial','animal_glean','nectar','omnivore','flutter','trawl','blood']
cap=load('analysis/nonfruit_digit_completion_v1/eligible_completed.csv.gz')
assert len(cap)==559 and not cap.duplicated(['block0','key']).any()
cap['method']='capture'
T=read('traits').set_index('accepted_key');S=read('species').set_index('accepted_key');V=read('trait_values');B=read('trait_basis')
U=pd.DataFrame({'peak':T.peak_frequency_khz,'band':T.call_bandwidth_khz,'mass':T.mass_g}).where(lambda z:z>0)
for r in load('analysis/trait_completion_v1/trait_overlay.csv').query("tier=='direct' and status=='filled'").itertuples():
    if r.key in U.index and r.trait in U and pd.isna(U.loc[r.key,r.trait]):U.loc[r.key,r.trait]=r.value
U.loc[S.family.reindex(U.index).eq('Pteropodidae'),['peak','band']]=np.nan
us=load('analysis/niche_three_traits_v1/scaling.csv').set_index('Unnamed: 0')
U=(np.log(U)-us.mean_log.reindex(U.columns))/us.sd_log.reindex(U.columns)
for c,f in [('ar','aspect_ratio'),('wl','wing_loading_N_m2')]:
    el=B[B.trait.eq(f)].set_index('accepted_key').basis.isin(['median of measured sources','value used in the synthesis'])
    measured=V[V.trait.eq(f)&V.estimated.eq(0)&V.value.gt(0)].accepted_key
    v=np.log(T[f].where(T[f].gt(0)&el.reindex(T.index,fill_value=False)&T.index.isin(measured)))
    U[c]=(v-v.mean())/v.std()
U=U.join(S[['family','genus']]).join(T.foraging_group.rename('guild'))
tot=load('analysis/ct_segment_roles_v1/total_traits.csv').query("dataset=='union_total'").set_index('key')[['t3','t5']]
U=U.join(tot)
a=load('analysis/nonfruit_digit_completion_v1/target_audit.csv').query("new_complete and not old_complete")
U.loc[a.key,'t3']=np.log(a.new_D3_mm.to_numpy())/np.log(1.1)
U.loc[a.key,'t5']=np.log(a.new_D5_mm.to_numpy())/np.log(1.1)
cols=['t3','t5','mass','peak','band','ar','wl']
for c in cols:
    np.testing.assert_allclose(cap[c],cap.key.map(U[c]),rtol=1e-8,atol=1e-8,equal_nan=True)
d=read('layer_records')
a=d[(d.method=='acoustic')&(d.tier=='A')&(d.primary_representation==1)&(d.n_layers==2)]
rows=[];audit=[]
for key,g in a.groupby(['landscape_id','source_id','panel','accepted_key'],dropna=False):
    f,s,p,k=key;reason='eligible'
    if f=='Greensboro':reason='prior_excluded'
    elif pd.isna(k):reason='unresolved'
    elif len(g)!=2 or set(g.layer)!=set(['upper','lower']):reason='incomplete_or_duplicate'
    elif not ((g['count']>=0)&(g['count']%1==0)&(g.effort>0)).all():reason='missing_count_or_effort'
    elif g['count'].sum()==0:reason='zero_total'
    audit.append(dict(forest=f,source_id=s,panel=p,key=k,reason=reason))
    if reason!='eligible':continue
    z=g.set_index('layer');l,u=z.loc['lower'],z.loc['upper'];n=l['count']+u['count']
    rows.append(dict(forest=f,source_id=s,panel=p,key=k,method='acoustic',lower_n=l['count'],upper_n=u['count'],lower_e=l.effort,upper_e=u.effort,n=n,lower_share=(l['count']/l.effort)/(l['count']/l.effort+u['count']/u.effort),block0='|'.join([f,s,p])))
ac=pd.DataFrame(rows).join(U,on='key')
pd.DataFrame(audit).to_csv(O/'acoustic_audit.csv',index=False)
fields=['forest','source_id','panel','key','method','lower_n','upper_n','lower_e','upper_e','n','lower_share','block0','family','genus','guild']+cols
d=pd.concat([cap[fields],ac[fields]],ignore_index=True)
d=d[d.family.notna()&d.guild.isin(G)].copy()
d['block']=d.method+'|'+d.block0+'|'+d.family+'|'+d.guild
d['y']=1-d.lower_share
assert not d.duplicated(['block','key']).any() and d.y.between(0,1).all()
env=pd.concat([load('analysis/gedi_layer_gap_v1/environment.csv').assign(origin='prior14'),load('analysis/acoustic_gedi_expansion_v1/environment_new.csv').assign(origin='prior4'),load('analysis/macro_digit_gedi_transfer_v1/environment_new.csv').assign(origin='new')],ignore_index=True)
assert not env.duplicated(['forest','support']).any()
# Fixed physically defined contrast: higher upper-minus-lower PAVD = less steep downward density gradient.
env['gradient']=env.upper-env.lower
env['mean_density']=(env.lower+env.middle+env.upper)/3
env.to_csv(O/'environment_all.csv',index=False)
d.to_csv(O/'base_profiles.csv.gz',index=False,compression={'method':'gzip','mtime':0})
base=['mass','t3','t5'];full=base+['peak','band','ar','wl']
sites=read('sites').set_index('site_id')
approx=set(sites[sites.coordinate_note.fillna('').str.contains('approximate',case=False)].index)|{'Nouragues','Pakitza','PedrasGrandes','Redwood_CA'}
def gate(x):
    x=x[x.groupby('block').key.transform('nunique')>=2].copy()
    ct=x.groupby('block')[['lower_n','upper_n']].transform('sum')
    return x[(ct>0).all(axis=1)].reset_index(drop=True)
def get(method,cohort,cc,threshold=1,support='primary',exclude=()):
    q=d[d.method.eq(method)&d.n.ge(threshold)&~d.forest.isin(exclude)].copy()
    if cohort=='nonfruit':q=q[q.guild.ne('fruit')]
    elif cohort!='all':q=q[q.guild.eq(cohort)]
    q=q.join(env[env.support.eq(support)&env.eligible].set_index('forest')[['gradient','mean_density','pgap','origin']],on='forest',how='inner')
    return gate(q.dropna(subset=cc+['gradient','mean_density','pgap']))
def weights(q):
    return (1/q.groupby('forest').key.transform('size')).to_numpy()
def ctr(x,q):
    c,_=pd.factorize(q.block,sort=False);n=np.bincount(c);s=np.zeros((len(n),x.shape[1]));np.add.at(s,c,x);return x-s[c]/n[c,None]
def norms(q,nms):
    # trait distribution weighted equally by forest; environment distribution by forest
    zz=q[nms].to_numpy();w=weights(q);mu=np.average(zz,axis=0,weights=w)
    sd=np.sqrt(np.average((zz-mu)**2,axis=0,weights=w));sd=np.maximum(sd,1e-10)
    return mu,sd
def design(q,cc,kind,pars):
    mu,sd,me,se=pars
    z=(q[cc].to_numpy()-mu)/sd
    e=(q[['gradient','mean_density','pgap']].to_numpy()-me)/se
    if kind=='mass':x=z[:,[0]]
    elif kind=='height':x=z
    elif kind=='mean':x=np.column_stack([z,z*e[:,1:2]])
    elif kind=='gradient':x=np.column_stack([z,z*e[:,0:1]])
    elif kind=='both':x=np.column_stack([z,z*e[:,1:2],z*e[:,0:1]])
    elif kind=='pgap':x=np.column_stack([z,z*e[:,2:3]])
    else:raise ValueError(kind)
    return ctr(x,q)
def parameters(q,cc):
    return (*norms(q,cc),*norms(q,['gradient','mean_density','pgap']))
def ridge(X,y,w,a):
    w=w/w.sum()
    return np.linalg.solve(X.T@(w[:,None]*X)+a*np.eye(X.shape[1]),X.T@(w*y))
alphas=[.001,.01,.1,1,10.]
def centered(q):return ctr(q.y.to_numpy()[:,None],q)[:,0]
def fit_predict(tr,te,cc,kind,alpha):
    pa=parameters(tr,cc)
    xt=design(tr,cc,kind,pa);xv=design(te,cc,kind,pa)
    b=ridge(xt,centered(tr),weights(tr),alpha)
    return xv@b
def matrices(q,cc,pa):
    mu,sd,me,se=pa
    z=(q[cc].to_numpy()-mu)/sd
    e=(q[['gradient','mean_density','pgap']].to_numpy()-me)/se
    n=len(cc)
    X=ctr(np.column_stack([z,z*e[:,1:2],z*e[:,0:1],z*e[:,2:3]]),q)
    cols={'mass':[0],'height':list(range(n)),'mean':list(range(2*n)),
          'gradient':list(range(n))+list(range(2*n,3*n)),
          'both':list(range(3*n)), 'pgap':list(range(n))+list(range(3*n,4*n))}
    return {k:X[:,v] for k,v in cols.items()}
def choose_all(tr,cc):
    scores={k:np.zeros(len(alphas)) for k in ['mass','height','mean','gradient','both','pgap']};n=0
    for f in sorted(tr.forest.unique()):
        x=tr[tr.forest.ne(f)].reset_index(drop=True);v=tr[tr.forest.eq(f)].reset_index(drop=True)
        if x.forest.nunique()<3 or x.key.nunique()<5:continue
        y=centered(v);pa=parameters(x,cc);XX=matrices(x,cc,pa);VV=matrices(v,cc,pa);w=weights(x);yt=centered(x)
        for kind in scores:
            xt=XX[kind];xv=VV[kind]
            scores[kind]+=[np.mean((y-xv@ridge(xt,yt,w,a))**2) for a in alphas]
        n+=1
    return {k:alphas[int(np.argmin(z))] for k,z in scores.items()} if n else {}
def metrics(q,pred):
    yy=centered(q);truth=[];pr=[]
    for _,g in q.assign(pred=pred).groupby('block'):
        for i,j in itertools.combinations(range(len(g)),2):
            dd=g.y.iloc[i]-g.y.iloc[j]
            if abs(dd)>1e-10:truth.append(np.sign(dd));pr.append(np.sign(g.pred.iloc[i]-g.pred.iloc[j]))
    return np.mean((yy-pred)**2),len(truth),np.mean((np.asarray(truth)*np.asarray(pr)+1)/2) if truth else np.nan
cov=[];folds=[];preds=[];fe=[]
def cv(q,method,cohort,model,scenario,cc,genus=False):
    ident=dict(method=method,cohort=cohort,trait_set=model,scenario=scenario,genus_exclusion=genus)
    row=dict(**ident,rows=len(q),forests=q.forest.nunique(),species=q.key.nunique(),blocks=q.block.nunique(),records=int(q.n.sum()),fit_folds=0)
    cov.append(row)
    if row['forests']<5 or row['species']<10:return
    for f in sorted(q.forest.unique()):
        te=q[q.forest.eq(f)].reset_index(drop=True);tr=q[q.forest.ne(f)].reset_index(drop=True)
        if genus:tr=gate(tr[~tr.genus.isin(te.genus)])
        if tr.forest.nunique()<4 or tr.key.nunique()<8:continue
        row['fit_folds']+=1
        y=centered(te)
        al=choose_all(tr,cc);pa=parameters(tr,cc);XX=matrices(tr,cc,pa);VV=matrices(te,cc,pa)
        if not al:raise ValueError('training fold')
        for kind,a in al.items():
            p=VV[kind]@ridge(XX[kind],centered(tr),weights(tr),a)
            mse,npair,acc=metrics(te,p)
            folds.append(dict(**ident,held=f,kind=kind,alpha=a,mse=mse,pairs=npair,pair_accuracy=acc,train_forests=tr.forest.nunique(),train_forest_ids=';'.join(sorted(tr.forest.unique())),train_species=tr.key.nunique(),test_rows=len(te),test_species=te.key.nunique()))
            for r,obs,pred in zip(te.itertuples(),y,p):preds.append(dict(**ident,held=f,kind=kind,key=r.key,block=r.block,observed=obs,predicted=pred))
def repeat(q):
    q=q.copy()
    while len(q):
        old=len(q);q=q[q.groupby('key').forest.transform('nunique')>=2];q=gate(q)
        if len(q)==old:break
    return q.reset_index(drop=True)
def fefit(q,cc,pa):
    if q.forest.nunique()<4 or q.key.nunique()<10:return None
    mu,sd,me,se=pa
    z=(q[cc].to_numpy()-mu)/sd;e=(q[['gradient','mean_density','pgap']].to_numpy()-me)/se
    x=np.column_stack([z*e[:,1:2],z*e[:,0:1]])
    F=np.column_stack([pd.get_dummies(q.block,dtype=float),pd.get_dummies(q.key,dtype=float)])
    w=weights(q);w=np.sqrt(w)
    X=x*w[:,None];Y=q.y.to_numpy()*w;F=F*w[:,None]
    Q,s,_=np.linalg.svd(F,full_matrices=False);Q=Q[:,s>s[0]*1e-10]
    X-=Q@(Q.T@X);Y-=Q@(Q.T@Y)
    if len(q)-Q.shape[1]-X.shape[1]<3 or np.linalg.matrix_rank(X)<X.shape[1]:return None
    beta=np.linalg.lstsq(X,Y,rcond=None)[0]
    return beta,np.linalg.cond(X)
def fe_test(q,method,cohort,model,scenario,cc):
    r=repeat(q);ident=dict(method=method,cohort=cohort,trait_set=model,scenario=scenario)
    row=dict(**ident,rows=len(r),forests=r.forest.nunique(),species=r.key.nunique(),blocks=r.block.nunique(),records=int(r.n.sum()),fit=False,condition=np.nan)
    p=parameters(r,cc) if len(r) else None
    b=fefit(r,cc,p) if p else None
    if b is None:fe.append(dict(**row,term='unavailable',beta=np.nan,lo=np.nan,hi=np.nan));return
    row['fit']=True;row['condition']=b[1];bb=b[0];se=[]
    for axis in ['forest','key','genus']:
        vals=[]
        for k in sorted(r[axis].unique()):
            m=fefit(repeat(r[r[axis].ne(k)]),cc,p)
            if m is not None:vals.append(m[0])
        if len(vals)==r[axis].nunique() and len(vals)>=3:
            z=np.array(vals);se.append(np.sqrt((len(z)-1)/len(z)*((z-z.mean(0))**2).sum(0)))
        else:se.append(np.repeat(np.nan,len(bb)))
    err=np.maximum.reduce(se);lim=t.ppf(.975,min(row['forests'],row['species'])-1)*err
    terms=[c+'x'+v for v in ['mean','gradient'] for c in cc]
    for i,c in enumerate(terms):fe.append(dict(**row,term=c,beta=bb[i],lo=bb[i]-lim[i],hi=bb[i]+lim[i],se_forest=se[0][i],se_species=se[1][i],se_genus=se[2][i]))
# Fixed support grid; no best-combination promotion.
for method in ['capture','acoustic']:
 for cohort in ['all','nonfruit','fruit','animal_glean','nectar','aerial']:
  for nm,cc in [('size',base),('full',full)]:
   q=get(method,cohort,cc)
   cv(q,method,cohort,nm,'primary',cc);fe_test(q,method,cohort,nm,'primary',cc)
   if method=='capture' and cohort in ['all','nonfruit']:
    cv(q,method,cohort,nm,'primary',cc,genus=True)
    for sc,kw in [('near',dict(support='near')),('highQ',dict(support='highQ')),('no_approx',dict(exclude=approx)),('n10',dict(threshold=10)),('no_Palanan',dict(exclude={'Palanan'})),('prior_only',dict(exclude=set(env[env.origin.eq('new')].forest)))]:
     z=get(method,cohort,cc,**kw);cv(z,method,cohort,nm,sc,cc);fe_test(z,method,cohort,nm,sc,cc)
   print(method,cohort,nm,len(q),q.forest.nunique(),q.key.nunique(),flush=True)
C=pd.DataFrame(cov);F=pd.DataFrame(folds);P=pd.DataFrame(preds);E=pd.DataFrame(fe)
ident=['method','cohort','trait_set','scenario','genus_exclusion'];summ=F.groupby(ident+['kind']).agg(folds=('held','nunique'),mse=('mse','mean'),pair_accuracy=('pair_accuracy','mean'),pairs=('pairs','sum')).reset_index()
# All methods evaluated on same held forests within a scenario, paired difference vs height baseline.
pivot=F.pivot(index=ident+['held'],columns='kind',values='mse').reset_index()
for kind in ['mass','mean','gradient','both','pgap']:pivot[kind+'_gain']=pivot.height-pivot[kind]
pivot['gradient_conditional_gain']=pivot['mean']-pivot['both']
for nm,df in [('coverage',C),('folds',F),('summary',summ),('paired_gains',pivot),('fe',E)]:
    df.to_csv(O/(nm+'.csv'),index=False)
P.to_csv(O/'predictions.csv.gz',index=False,compression={'method':'gzip','mtime':0})
inputs.extend([O/'run.py',O/'PLAN.md',O/'candidates.csv',O/'fetch.py',O/'environment.py'])
pd.DataFrame([dict(path=str(f.relative_to(R)),sha256=hashlib.sha256(f.read_bytes()).hexdigest(),bytes=f.stat().st_size) for f in sorted(set(inputs))]).to_csv(O/'input_receipts.csv',index=False)
print('PASS',len(C),len(F),len(P),len(E),flush=True)

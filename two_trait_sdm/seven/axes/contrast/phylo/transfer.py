"""Out-of-forest fixed-effect tests, no target species random effects."""
from fit import *
rows=[]
for case in ['main','family','n10']:
 for endpoint in ['rank','share','response']:
  base=d.copy()
  if case=='family':base=base[base.family=='Phyllostomidae']
  if case=='n10':base=base[base.total>=10]
  base=filter_d(base,False)
  for group in itertools.combinations(sorted(base.f.unique()),1 if endpoint=='rank' else 2):
   mask=base.f.isin(group)
   a=filter_d(base[~mask],endpoint!='rank')
   b=base[mask].copy()
   if endpoint!='rank' and len(set(b[b.f==group[0]].key)&set(b[b.f==group[1]].key))<2:continue
   pc,_,_=pca(a,a)
   a['axis']=pc[:,0];b['axis']=pca(a,b)[0][:,0]
   fields=['digit','axis','log_mass']
   sp=a.drop_duplicates('key')[fields]
   tr=((a[fields]-sp.mean())/sp.std()).values
   te=((b[fields]-sp.mean())/sp.std()).values
   y,_,B,V,info,_=build(a,endpoint)
   # build supplies projected outcomes and variance kernels only. Discard its full-cohort PCs.
   N=pd.get_dummies(a[['key','panel'] if endpoint!='rank' else ['panel']],dtype=float).values
   Q=null_space(N.T).T
   if endpoint!='rank':
    c=a.drop_duplicates('f').C
    tr*=((a.C-c.mean())/c.std()).values[:,None]
    te*=((b.C-c.mean())/c.std()).values[:,None]
    if endpoint=='response':
     n=b.total;r=b.r;u=np.rint(n*b.q*r/(1-b.q+b.q*r))
     b['q']=np.log((u+.5)/(n-u+.5)/r)
   X=Q@tr
   for name,idx in [('mass',[2]),('digit_mass',[0,2]),('call_mass',[1,2]),('both_mass',[0,1,2])]:
    assert np.linalg.matrix_rank(X[:,idx])==len(idx)
    bet,G,_,_=reml(y,X[:,idx],B,V)
    b['pred']=te[:,idx]@bet
    def record(t,panel):
     i,j=np.triu_indices(len(t),1)
     obs=t.q.values[i]-t.q.values[j];pred=t.pred.values[i]-t.pred.values[j]
     good=abs(obs)>1e-9
     rate=np.mean(np.where(abs(pred[good])<1e-9,.5,(pred[good]*obs[good])>0)) if good.any() else np.nan
     rows.append([case,endpoint,name,'|'.join(group),panel,len(i),rate,abs(obs).mean(),abs(obs-pred).mean() if endpoint!='rank' else np.nan])
    if endpoint=='rank':
     for p,h in b.groupby('panel'):record(h,p)
    else:
     for p,v in b[b.f==group[0]].groupby('panel'):
      for o,w in b[b.f==group[1]].groupby('panel'):
       h=v.merge(w,on='key',suffixes=['1','2'])
       if len(h)>1: record(pd.DataFrame(dict(q=h.q2-h.q1,pred=h.pred2-h.pred1)),p+'_'+o)
 print(case,flush=True)
t=pd.DataFrame(rows,columns='case endpoint model fold panel n accuracy observed mae'.split())
t.to_csv('folds.csv',index=False)
u=t.groupby(['case','endpoint','model','fold']).mean(numeric_only=True).reset_index()
g=u.groupby(['case','endpoint','model']).agg(folds=('fold','size'),accuracy=('accuracy','mean'),observed=('observed','mean'),mae=('mae','mean'))
g.to_csv('performance.csv')
print(g.round(4))


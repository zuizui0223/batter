import pandas as pd,numpy as np,zipfile,sys,hashlib
assert hashlib.sha256(open(sys.argv[1],'rb').read()).hexdigest()=='d4285cb9bdc3643d057e5a0214aa47ec52b9e741df8a84e4e13bde1bd1744c86'
z=zipfile.ZipFile(sys.argv[1])
def read(f,sep=',',**kw):
 return pd.read_csv(z.open(next(n for n in z.namelist() if n.endswith('/'+f))),sep=sep,keep_default_na=False,**kw)
meta=read('community_matrix_metadata.csv')
m=read('guano_MT_comm_matrix.csv',index_col=0)
tax=read('taxonomy_crosswalk.tsv','\t').set_index('Species_Name').loc[m.columns]
from itertools import permutations
assert m.index.is_unique and set(m.index)==set(meta.Sample_ID) and m.isin([0,1]).all().all()
meta=meta.set_index('Sample_ID').loc[m.index]
meta['r']=meta.Sampling_round
meta['c']=meta.Colony
M=meta[meta.Type=='Malaise']
G=meta[(meta.Type=='Guano')&(meta.Guano_Type=='EP')&(meta.c!='WI')]
assert len(M)==370 and len(G)==165
night=M[M.Time_of_Day.isin(['Night','Evening'])]
assert len(night)==185
K=['c','r']
eff=night.groupby(K).Time.agg(['size','nunique'])
eff.to_csv('effort14.tsv',sep='\t')
ok=eff[eff['nunique']==6].index
def valid(d):return d[d.set_index(K).index.isin(ok)]
G,N=valid(G),valid(night)
assert (len(G),len(N),len(ok))==(155,180,17)
assert N.groupby(K+['Site']).Time.nunique().eq(6).all()

from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits
threadpool_limits(limits=1)

tax['Family']=tax.Family.replace('','unassigned_Hymenoptera')
tax['Label']=tax.index
ng,nn=G.groupby(K).size().loc[ok],N.groupby(K).size().loc[ok]
days=valid(M[M.Time_of_Day.isin(['Morning','Afternoon'])])
assert (days.groupby(K).size().loc[ok]==nn).all()
rows=[];pred=[];desc=[];coverage=[]
ranks=['Order','Family','Genus','Label']
for group,mask in [('all',tax.Order.notna()),('lep',tax.Order.eq('Lepidoptera')),('other',tax.Order.ne('Lepidoptera'))]:
 traps={}
 for rank in ranks:
  if rank=='Order' and group=='lep':continue
  order=group+'_'+rank
  key=tax.loc[mask,rank]
  w=m.loc[:,mask].T.groupby(key).max().T
  assert w.sum(axis=1).ge(0).all()
  def sums(d):return w.loc[d.index].groupby([d.c,d.r]).sum().loc[ok]
  g,n,day=sums(G),sums(N),sums(days)
  ids=w.columns
  traps[rank]=n.loc[:,key.tolist()].values/nn.values[:,None]
  y=(g[ids]>0).values.astype(int)
  tr=n[ids].values/nn.values[:,None]
  dy=day[ids].values/nn.values[:,None]
  cs,rs=map(np.array,zip(*ok))
  H=[];T=[];L=[];D=[];O=[];P=[];known=[]
  for i,(col,r) in enumerate(ok):
   past=rs<r
   local=past&(cs==col)
   other=(rs==r)&(cs!=col)
   histories=[y[past].mean(0) if past.any() else np.zeros(len(ids)),y[local].mean(0) if local.any() else np.zeros(len(ids))]
   H.append(np.stack(histories+[np.full(len(ids),ng.iloc[i]/10)],1))
   T.append(tr[i])
   D.append(dy[i])
   L.append(tr[local][-1] if local.any() else np.zeros(len(ids)))
   O.append(tr[other].mean(0))
   P.append(tr[local].mean(0) if local.any() else np.zeros(len(ids)))
   known.append((y[past].sum(0)+tr[rs<=r].sum(0))>0)
   for lo,hi in [(0,0),(1,1),(2,999)]:
    sel=n.loc[(col,r),ids].between(lo,hi).values
    desc.append([order,col,r,lo,sel.sum(),y[i,sel].sum()])
  H=np.array(H)
  def add(t):return np.concatenate([H,np.sqrt(np.array(t))[:,:,None]],axis=2)
  models={'history':H,'current':add(T),'lag':add(L),'day':add(D),'other':add(O),'past_traps':add(P),'trap_only':np.stack([np.sqrt(tr),H[:,:,2]],axis=2),'past_plus_current':np.concatenate([add(P),np.sqrt(tr)[:,:,None]],axis=2)}
  if rank=='Label':
   assert np.array_equal(tr,traps['Label'][:,tax.index[mask].get_indexer(ids)])
   def feature(k):return np.sqrt(traps[k][:,tax.index[mask].get_indexer(ids)])[:,:,None]
   for k in traps:
    models['fixed_'+k]=np.concatenate([H,feature(k)],axis=2)
    models['nested_'+k]=np.concatenate([H]+[feature(j) for j in traps if ranks.index(j)<=ranks.index(k)],axis=2)
   for tag,arr in [('other',O),('lag',L),('day',D)]:models['nested_'+tag]=np.concatenate([models['nested_Genus'],np.sqrt(np.array(arr))[:,:,None]],axis=2)
  for r in [5,6,7]:
   fit=(rs<r)&(rs>=3)
   test=rs==r
   assert max(rs[fit])<r
   for i in np.where(test)[0]:
    coverage.append([order,cs[i],r,len(ids),int(known[i].sum()),y[i].sum(),y[i,known[i]].sum(),y[i,tr[i]>0].sum()])
   for model,X in list(models.items())+[('rolling_'+k,models[k]) for k in ['history','current','nested_Label'] if k in models]:
    for C in ([.1,1,10] if model in ['history','current'] else [1]):
     clf=LogisticRegression(C=C,solver='lbfgs',max_iter=500,tol=1e-9)
     train=fit[:,None] & (np.array(known) if model.startswith('rolling') else np.ones_like(y,dtype=bool))
     clf.fit(X[train],y[train])
     assert clf.n_iter_[0]<500
     for i in np.where(test)[0]:
      pr=clf.predict_proba(X[i])[:,1]
      if C==1 and model in ['current','history','nested_Label','nested_other']:
       pred.append(pd.DataFrame(dict(order=order,colony=cs[i],r=r,label=ids,model=model,truth=y[i],prob=pr,trap_rate=tr[i],known=known[i])))
      for scope,sel in [('all',np.ones(len(ids),bool)),('known',known[i])]:
       if model.startswith('rolling') and scope=='all':continue
       a,b=y[i,sel],pr[sel]
       loss=-np.where(a,np.log(b),np.log1p(-b)).mean()
       rows.append([order,cs[i],r,scope,model,C,len(a),sum(a),loss,((a-b)**2).mean(),average_precision_score(a,b) if sum(a) else np.nan])
def save(data,cols,name):
 d=pd.DataFrame(data,columns=cols.split())
 d.to_csv(name+'.tsv',sep='\t',index=False)
 return d
pd.concat(pred).to_csv('predictions14.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
d=save(rows,'order colony round scope model C n positives logloss brier AP','scores14')
q=save(desc,'order colony round bottles_min labels positives','frequency14')
cov=save(coverage,'order colony round dictionary known positives covered current_hits','coverage14')
z1=d.groupby(['order','scope','C','model','colony'])[['logloss','brier','AP']].mean()
a=z1.groupby(level=[0,1,2,3]).mean().reset_index()
a.to_csv('summary14.tsv',sep='\t',index=False)

res=[]
for (order,scope,C),a1 in a.groupby(['order','scope','C']):
 t=a1.set_index('model')
 for base,alt in [('history','current'),('past_traps','past_plus_current'),('rolling_history','rolling_current'),('other','current'),('day','current'),('lag','current'),('nested_Genus','nested_Label'),('nested_other','nested_Label'),('nested_day','nested_Label'),('nested_lag','nested_Label'),('current','nested_Label'),('rolling_history','rolling_nested_Label')]+[('history',col) for col in t.index if col.startswith(('fixed_', 'nested_'))]:
  if base not in t.index or alt not in t.index:continue
  r0=d[(d.order==order)&(d.scope==scope)&(d.C==C)].pivot(index=['colony','round'],columns='model',values='logloss')
  gain=r0[base]-r0[alt]
  res.append([order,scope,C,base,alt,100*(1-t.loc[alt,'logloss']/t.loc[base,'logloss']),(gain>0).sum(),(gain.groupby(level=0).mean()>0).sum()])
r=save(res,'order scope C baseline augmented reduction_pct wins colonies','gains14')

print(r.query("scope=='all' and C==1 and baseline=='history' and (augmented=='current' or order=='all_Label')").round(3).to_string(index=False))


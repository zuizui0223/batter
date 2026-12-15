from pathlib import Path
import pandas as pd, numpy as np, itertools as it, zipfile, hashlib, sys
src=Path(sys.argv[1])
assert hashlib.sha256(src.read_bytes()).hexdigest()=='bb39de1409b64d27a8b9e166727f3d5b8e50a227347848a69d2ec4437029158a'
z=zipfile.ZipFile(src)
def read(k):
 return pd.read_csv(z.open(next(n for n in z.namelist() if n.endswith('/'+k+'_profiles.tsv.gz'))),compression='gzip',sep='\t',keep_default_na=False)
S,T=read('source'),read('target')
def cos(a,b):
 return a@b/(np.linalg.norm(a)*np.linalg.norm(b))
def save(rows,name):
 pd.DataFrame(rows).to_csv(name+'.tsv',sep='\t',index=False)
summary=[]
pairs=[]
dates=[]
loo=[]
for setting in S.setting.unique():
 tables=[]
 for df,time in [(S,'round'),(T,'date')]:
  x=df[df.setting==setting].pivot(index=['species','colony',time],columns='category',values='d')
  assert np.allclose(x.sum(axis=1),1) and not x.isna().any().any()
  tables.append(x)
 X,Y=tables
 assert X.columns.equals(Y.columns)
 def means(x):
  return x.groupby(level=[0,1]).mean()
 def diff(x):
  a=x.groupby(level=0).mean()
  assert list(a.index)==['Plecotus auritus','Plecotus austriacus']
  return (a.iloc[0]-a.iloc[1]).values
 U,V=means(X),means(Y)
 a,b=diff(U),diff(V)
 matched=[]
 for W in [X,Y]:
  bypair=[]
  for i,j in it.product(*[list(w.droplevel(0).groupby(level=0)) for _,w in W.groupby(level=0)]):
   delta=(i[1].droplevel(0)-j[1].droplevel(0)).dropna()
   assert len(delta)
   bypair.append(delta.mean().values)
   if W is Y and setting=='primary':
    pairs.append(dict(auritus=i[0],austriacus=j[0],common_dates=len(delta),cosine=cos(a,bypair[-1])))
  matched.append(np.mean(bypair,axis=0))
 same=(a*b>0)
 both=(a*b!=0)
 summary.append(dict(setting=setting,cosine=cos(a,b),paired=cos(*matched),sqrt_context=cos(diff(means(np.sqrt(X))),diff(means(np.sqrt(Y)))),aligned=same.sum(),opposed=both.sum()-same.sum(),total=len(a)))
 if 'Noctuidae' in X:
  for region,w in [('DE',X),('Geneva',Y)]:
   summary[-1][region+'_Noctuidae_diff']=diff(means(w))[list(w.columns).index('Noctuidae')]
  def rest(w):
   m=w.drop(columns='Noctuidae')
   assert m.sum(axis=1).min()>0
   return means(m.div(m.sum(axis=1),axis=0))
  summary[-1]['without_Noctuidae']=cos(diff(rest(X)),diff(rest(Y)))
 if setting!='primary':continue
 for region,w in [('DE',X),('Geneva',Y)]:
  v=w.Noctuidae
  out=v.groupby(level=[0,1]).agg(['mean','size',lambda q:(q>0).sum()])
  out.columns=['share','contexts','positive']
  out.to_csv(region+'_colonies.tsv',sep='\t')
  times=v.groupby(level=[2,0]).mean().unstack()
  times['diff']=times.iloc[:,0]-times.iloc[:,1]
  times.to_csv(region+'_rounds.tsv',sep='\t')
  ref=pd.read_csv(z.open(next(n for n in z.namelist() if n.endswith('/primary_family_table.tsv'))),sep='\t',keep_default_na=False)
  col=('source' if region=='DE' else 'target')+'_species_arithmetic_mean_d'
  for sp,g in means(w).groupby(level=0):
   vals=ref.loc[ref.species==sp].set_index('category')[col].loc[w.columns]
   assert np.max(abs(g.mean()-vals))<1e-12
 print('share of abs products',abs(a*b)[list(X.columns).index('Noctuidae')]/abs(a*b).sum())
 for t,w in Y.groupby(level=2):
  dates.append(dict(date=t,n=len(w),cosine=cos(a,diff(w))))
 for tag,W in [('DE',U),('Geneva',V)]:
  for k in W.index:
   q=diff(W.drop(index=[k]))
   loo.append(dict(region=tag,removed=k[1],cosine=cos(q,b) if tag=='DE' else cos(a,q)))
 rows=[]
 for k,c in enumerate(X.columns):
  def omit(x):
   w=x.drop(columns=c)
   if w.sum(axis=1).min()<=0:return None
   return diff(means(w.div(w.sum(axis=1),axis=0)))
  m,n=omit(X),omit(Y)
  rows.append(dict(category=c,DE_difference=a[k],Geneva_difference=b[k],dot_term=a[k]*b[k],cosine_without_category=np.nan if m is None or n is None else cos(m,n)))
 save(sorted(rows,key=lambda r:-abs(r['dot_term'])),'categories')
 def perm(W):
  n=sum(W.index.get_level_values(0)=='Plecotus auritus')
  for idx in it.combinations(range(len(W)),n):
   sel=np.isin(np.arange(len(W)),idx)
   yield ','.join(W.index.get_level_values(1)[sel]),W.values[sel].mean(0)-W.values[~sel].mean(0)
 ranks=[dict(DE_auritus=i,Geneva_auritus=j,cosine=cos(g,h),at_least_observed=cos(g,h)>=cos(a,b)-1e-12) for (i,g),(j,h) in it.product(perm(U),perm(V))]
 save(ranks,'label_reference')
 print(sum(r['at_least_observed'] for r in ranks),len(ranks))
save(summary,'summary')
save(dates,'dates')
save(pairs,'pairs')
save(loo,'leave_colony')


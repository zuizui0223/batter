import numpy as np,pandas as pd,itertools
E=pd.read_csv('environment.csv')
d=pd.read_csv('../forest31_stage_v9/matched_structure.csv')
EU=['Aargau','Bavarian','Thayatal'];NT=['Amana','BDFFP','Nouragues']
results=[]
def test(z,label,sup='main',weight=True,trait='aspect_ratio_gap',response='upper_gap'):
 z=z[z.groupby('pair').forest.transform('size')>=2].copy()
 w=1/np.sqrt(z.groupby('forest').pair.transform('size').values) if weight else np.ones(len(z))
 C=pd.get_dummies(z[['forest','pair']],dtype=float).values*w[:,None]
 R=(np.eye(len(z))-C@np.linalg.pinv(C))*w[None,:]
 df=len(z)-np.linalg.matrix_rank(C)
 if df<2:return
 y=R@z[response].values
 blocks=[[x for x in g if x in set(z.forest)] for g in (EU,NT)]
 order=sum(blocks,[])
 ix=pd.Index(order).get_indexer(z.forest)
 perm=np.array([a+b for a,b in itertools.product(*[itertools.permutations(range(j,j+len(g))) for j,g in [(0,blocks[0]),(len(blocks[0]),blocks[1])]])])
 e=E[E.support==sup].set_index('forest').loc[order]
 X={col:(R@(z[trait].values[:,None]*e[col].values[perm][:,ix].T)).T for col in e.columns[3:]}
 def save(name,a,two):
  if not np.isfinite(a).all():return
  p=np.mean(abs(a)>=abs(a[0])-1e-9) if two else np.mean(a>=a[0]-1e-9)
  results.append([label,sup,trait,response,len(z),z.pair.nunique(),len(order),df,name,a[0],p,len(a)])
 for col,u in X.items():
  if np.min(np.linalg.norm(u,axis=1))<1e-10:continue
  save(col,u@y/np.linalg.norm(y)/np.linalg.norm(u,axis=1),True)
 def rsq(keys):
  A=np.stack([X[k] for k in keys],axis=-1)
  if df<=len(keys) or np.linalg.matrix_rank(A).min()<len(keys):return None
  yhat=(A@(np.linalg.pinv(A)@y)[...,None])[:,:,0]
  return 1-((y-yhat)**2).sum(axis=1)/(y@y)
 if df>2:
  for first,second in [('run10','amount10'),('amount10','excess10'),('excess10','amount10'),('step','avg'),('run10','avg')]:
   u=X[first];h=X[second]
   unit=h/np.linalg.norm(h,axis=1,keepdims=True)
   a=u-unit*(u*unit).sum(axis=1,keepdims=True)
   b=y-unit*(y*unit).sum(axis=1,keepdims=True)
   if min(np.linalg.norm(a,axis=1))>1e-10:
    save(first+'_given_'+second,(a*b).sum(axis=1)/np.linalg.norm(a,axis=1)/np.linalg.norm(b,axis=1),True)
 base=rsq(['mid','pgap'])
 if base is not None:save('R2_base',base,False)
 for second in ['run10','excess10']:
  keys=['step',second]
  a=rsq(keys)
  if a is not None:save('R2_'+second,a,False)
for sup in E.support.unique():
 for label,z in [('pool',d),('Myotis',d[d.genus=='myotis']),('tropics',d[d.forest.isin(NT)]),('balanced',d[d.groupby('pair').forest.transform('size')==3])]:test(z,label,sup)
for f in EU+NT:test(d[d.forest!=f],'omit_'+f)
for t in ['finger','peak_frequency_khz_gap']:test(d,'alternative',trait=t)
test(d,'smooth',response='smooth');test(d,'equal_records',weight=False)
for n in [8,10]:test(d[(d.nleft>=n)&(d.nright>=n)],'n'+str(n))
for b in sorted(set(d.left)|set(d.right)):test(d[(d.left!=b)&(d.right!=b)],'drop_'+b)
r=pd.DataFrame(results,columns='panel support trait outcome rows pairs forests residual_dimensions metric statistic p permutations'.split())
r.to_csv('tests.csv',index=False,float_format='%.10g')
print(r.query("support=='main' and panel=='pool'")[['metric','statistic','p']].round(4).to_string(index=False))
print(r.query("support=='main' and panel in ['Myotis','tropics','balanced'] and metric in ['step','run10','excess10','R2_run10']")[['panel','metric','statistic','p']].round(4).to_string(index=False))

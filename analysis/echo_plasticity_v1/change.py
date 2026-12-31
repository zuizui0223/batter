from plastic import *
os.environ['REGION']='1'
rows=[]
def single(v,case,perm=999):
 f,ix=permutations(v,perm)
 h=v.merge(v,on='id',suffixes=('A','B'));h=h[h.forestA<h.forestB].copy()
 w=1/h.id.map(h.id.value_counts()).values;w/=w.sum()
 A=f.index.get_indexer(h.forestA);B=f.index.get_indexer(h.forestB)
 x=f.op.values/f.op.std(ddof=0)
 U=traits(v);z=U.loc[h.batA]
 nm=['combo','short','ratio','mass']
 if case=='bones':
  z['bone_combo']=z.short*z.alloc;nm+=['bone_combo','alloc']
 ids=keys.get_indexer(h.batA)
 D=np.c_[z[nm].values,pd.get_dummies(h.guildA,dtype=float).values,h.methodA.eq('acoustic').values*1.]
 counts=1/np.sqrt(h.nA.values)+1/np.sqrt(h.nB.values)
 y=abs(h.upper_shareA-h.upper_shareB).values
 def fit(x):
  gap=abs(x[B]-x[A])
  X=np.c_[D*gap[:,None],D,counts]
  return (np.linalg.pinv(X.T@(w[:,None]*X))@(X.T@(w*y)))[:len(nm)]
 b=fit(x);sim=np.array([fit(x[k]) for k in ix[1:]])
 for j,name in enumerate(nm):
  rows.append([case,name,len(U),len(f),len(h),w@y,b[j],(1+sum(abs(sim[:,j])>=abs(b[j])-1e-10))/(perm+1)])
for mode in ['main','strict','nonEU','bones','fruit','insects']:
 single(panel(mode=mode),mode)
single(panel(cut=10),'n10')
q=pd.DataFrame(rows,columns='label term species forests comparisons mean_abs_change beta shuffle'.split())
q.to_csv('absolute.csv',index=False);print(q.query('term=="combo" or label=="main"').round(4))

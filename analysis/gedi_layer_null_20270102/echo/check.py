from model import *
h=eligible(d,False).reset_index(drop=True)
assert len(h)==672 and E.loc[h.f.unique()].shots.sum()==15353
w=np.sqrt(1/h.groupby('panel').a.transform('size')/h.groupby('f').m.transform('nunique')).values
D=pd.get_dummies(h.block,dtype=float).values
rng=np.random.default_rng(20270102)
B=4999
Y=np.zeros((len(h),B+1))
for block,v in h.groupby('block'):
 f,m,g=block.split('|')
 u=b.query('forest==@f and method==@m and guild==@g').set_index('bat').upper_share
 a=np.vstack([u.values,rng.permuted(np.tile(u.values,(B,1)),axis=1)])
 Y[v.index]=abs(a[:,u.index.get_indexer(v.a)]-a[:,u.index.get_indexer(v.b)]).T
assert np.allclose(Y[:,0],abs(h.y))
# Reassign entire forest profiles only among forests with matching observation methods.
F=h.groupby('f').m.apply(lambda x:','.join(sorted(set(x))))
idx=np.tile(np.arange(len(F)),(B+1,1))
for m in F.unique():
 j=np.where(F==m)[0];idx[1:,j]=rng.permuted(idx[1:,j],axis=1)
out=[]
for key in ['echo','log']:
 x=h[[key,'wing','mass','freq','kin']].abs().values
 L=np.linalg.pinv(np.c_[x,D]*w[:,None])[0]*w
 for k in ['gap','density','run5','open5','order5','run10','run15','wd_density','wd_run5','wd_order5','wd_run10','wd_run15']:
  v=np.ones(len(F)) if k=='gap' else abs(E.loc[F.index,k].values)
  R=(L*v[F.index.get_indexer(h.f)])@Y
  S=v[idx]@pd.Series(L*Y[:,0]).groupby(h.f).sum().values
  assert np.isclose(R[0],S[0])
  for method,r in [('height',R),('profile',S)]:
   if k=='gap' and method=='profile':continue
   out.append([key,k,method,r[0],r[1:].mean(),*np.quantile(r[1:],[.025,.975]),(1+sum(r[1:]>=r[0]-1e-10))/(B+1)])
r=pd.DataFrame(out,columns='axis metric permutation beta expected q025 q975 p_upper'.split())
r.to_csv('permutations.csv',index=False)
print(r.round(5).to_string(index=False))
rows=[]
for key in ['density','run5']:
 for s in sorted(set(h.a)|set(h.b)):
  u=h[(h.a!=s)&(h.b!=s)]
  for mode in ['exposure','modulation']:
   rows.append([s,key,mode,fit(u,key,mode,'echo',False)[0]])
pd.DataFrame(rows,columns='omit metric test beta'.split()).to_csv('species.csv',index=False)

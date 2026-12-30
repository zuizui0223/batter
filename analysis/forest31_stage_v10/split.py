import numpy as np,pandas as pd,itertools
a=pd.read_csv('per_shot.csv.gz')
assert len(a)==a.shot.nunique()==19295
assert (a.run10<=a.amount10).all()
a['split']=a.run10<a.amount10
assert a.split.sum()==322
s=a.groupby(['forest','amount10']).split.agg(['size','sum','mean']).reset_index()
s.to_csv('splits.csv',index=False)
v=pd.read_csv('../forest31_stage_v9/matched_structure.csv')
w=1/np.sqrt(v.groupby('forest').pair.transform('size').values)
C=pd.get_dummies(v[['forest','pair']],dtype=float).values*w[:,None]
R=(np.eye(len(v))-C@np.linalg.pinv(C))*w[None,:]
y=R@v.upper_gap.values
g=['Aargau','Bavarian','Thayatal','Amana','BDFFP','Nouragues']
perms=np.array([i+j for i in itertools.permutations(range(3)) for j in itertools.permutations(range(3,6))])
out=[]
for total in [10,15]:
 z=s[s.amount10==total].set_index('forest').reindex(g)
 print(z)
 if z['size'].isna().any():continue
 f=1-z['mean'].to_numpy()
 X=R@(v.aspect_ratio_gap.values[:,None]*f[perms][:,pd.Index(g).get_indexer(v.forest)].T)
 r=(y@X)/(np.linalg.norm(y)*np.linalg.norm(X,axis=0))
 out.append([total,z['size'].sum(),z['sum'].sum(),z['size'].min(),r[0],np.mean(abs(r)>=abs(r[0])-1e-10)])
p=pd.DataFrame(out,columns='amount_m shots split min_forest_n partial_r p_exact'.split())
print(p);p.to_csv('split_test.csv',index=False)

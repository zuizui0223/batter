"""python3 triangle.py : finger ratio, food-plant height and height in the forest in the same leaf-nosed species (exploratory, asked while choosing the main line)"""
import io,contextlib; src=open('bats_only.py').read()
with contextlib.redirect_stdout(io.StringIO()): exec(src.split("for nm,D in(('all',s)")[0])
br=pd.read_csv('../three_factors_v1/inputs/forest_species_bridge.csv.gz'); d=br[(br.guild=='fruit')&(br.method=='capture')].rename(columns={'bat_key':'key'}).copy(); d['y']=d.log_rate_ratio; d['finger']=d.key.map(s.finger); d['food']=d.key.map(s.value); d['mass']=d.key.map(s.mass); d['family']=d.key.map(s.family)
d=d[(d.family=='Phyllostomidae')].dropna(subset=['finger','food','y']); d=d[d.groupby('forest').key.transform('nunique')>=4]; ks=sorted(d.key.unique()); print('rows',len(d),'species',len(ks),'forests',d.forest.nunique())
u=s.loc[ks]; print('finger vs food height among these species rho %.2f'%float((rk(u.finger)*rk(u.value)).mean()))
fo=pd.factorize(d.forest)[0]; ki=pd.Categorical(d.key,categories=ks).codes; w=1/d.groupby('forest').key.transform('size').values
def cen(v): m=np.bincount(fo,v)/np.bincount(fo); return v-m[fo]
Y=cen(d.y.values.astype(float))
def r2(M_): 
    X=np.column_stack([cen(m[ki]) for m in M_]); sw=np.sqrt(w)[:,None]; b=np.linalg.lstsq(X*sw,Y*sw[:,0],rcond=None)[0]; e=Y-X@b; return 1-(w*e*e).sum()/(w*Y*Y).sum(),b
z=lambda a:(a-a.mean())/a.std(); F,H_=z(u.finger.values),z(u.value.values); A,B,C=r2([F]),r2([H_]),r2([F,H_]); print('R2 finger %.2f food %.2f both %.2f | slopes alone %.2f %.2f together %.2f %.2f'%(A[0],B[0],C[0],A[1][0],B[1][0],*C[1]))
g=np.random.default_rng(8); N=4999; Lc=np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in ks]))+1e-6*np.eye(len(ks)))
def P(ob,f): a=[f(g.permutation(len(ks)),None) for _ in range(N)]; b=[f(None,z(Lc@g.standard_normal(len(ks)))) for _ in range(N)]; return [(1+(np.array(q)>=ob).sum())/(N+1) for q in(a,b)]
print('P shuffle/tree finger alone',P(A[0],lambda p,t_:r2([F[p] if t_ is None else t_])[0]),'food alone',P(B[0],lambda p,t_:r2([H_[p] if t_ is None else t_])[0])); print('  added to the other: finger',P(C[0]-B[0],lambda p,t_:r2([H_,F[p] if t_ is None else t_])[0]-B[0]),'food',P(C[0]-A[0],lambda p,t_:r2([F,H_[p] if t_ is None else t_])[0]-A[0]))

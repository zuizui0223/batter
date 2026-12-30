from analysis import *
import itertools
rng=np.random.default_rng(123)
B=4999
ix=pd.Index(trees['keys']).get_indexer(z.index)
dist=np.median(trees['C'][:,0,0,None,None]-trees['C'][:,ix][:,:,ix],axis=0)
finger=z.finger.values;mass=z.mass.values
idx=draws(z.family.values,B,rng);idxg=draws(z.index.str.split('_').str[0].values,B,rng)
out=[];cases=[]
for name,mask in [('mapped',f.match!='missing'),('exact',f.match=='exact')]:
 s=d[d.plant.isin(f[mask].plant)]
 for age in [0,60,100]:
  rows=[]
  for u,g in s.groupby('unit'):
   groups=[(z.index.get_loc(k),f.index[f.plant.isin(q.plant)].to_numpy()) for k,q in g.groupby('bat')]
   for (i,p),(j,q) in itertools.combinations(groups,2):
    M=H[np.ix_(p,q)]
    ok=(M>=age) if age else np.ones_like(M,bool)
    if age:ok&=f.genus.to_numpy()[p,None]!=f.genus.to_numpy()[None,q]
    if not ok.any():continue
    a,b=np.where(ok)
    dh=f.h.values[p[a]]-f.h.values[q[b]]
    rows.append([u,i,j,dh.mean(),abs(dh).mean(),M[ok].mean(),len(dh),ok.all()])
  a=pd.DataFrame(rows,columns='unit i j dh absdh age links strict'.split())
  a['sample']=name;a['cut']=age;cases.append(a)
  for rule in (['all'] if not age else ['filtered','disjoint']):
   b=a[a.strict].copy() if rule=='disjoint' else a.copy()
   i=b.i.values;j=b.j.values;wt=1/b.groupby('unit').unit.transform('size').to_numpy()
   for typ in ['distance','signed']:
    if typ=='distance':
     A=np.c_[np.ones(len(i)),abs(mass[i]-mass[j]),np.log1p(dist[i,j]),b.age]
     y=b.absdh.values
    else:A=(mass[i]-mass[j])[:,None];y=b.dh.values
    U=np.sqrt(wt);Q=np.linalg.qr(A*U[:,None])[0];y=y*U;y-=Q@(Q.T@y)
    def test(X):
     x=X[:,i]-X[:,j]
     if typ=='distance':x=abs(x)
     x=x.T*U[:,None];x-=Q@(Q.T@x)
     return (y@x)/(np.linalg.norm(y)*np.linalg.norm(x,axis=0))
    r=test(finger[None,:])[0]
    ps=[(1+np.sum(np.abs(test(finger[o]))>=abs(r)-1e-12))/(B+1) for o in (idx,idxg)]
    out.append([name,age,rule,typ,len(b),len(set(i)|set(j)),b.unit.nunique(),len(set(zip(i,j))),r,*ps])
a=pd.concat(cases);a['bat1']=z.index[a.i];a['bat2']=z.index[a.j];a.to_csv('comparisons.csv.gz',index=False)
r=pd.DataFrame(out,columns='sample cut rule test rows bats units pairs r p_family p_genus'.split())
r.to_csv('local.csv',index=False);print(r.round(4).to_string(index=False))

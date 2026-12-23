from test import *
e=pd.read_csv('pair.csv')
out=[]
for m,v in e.groupby('model'):
 for name,b in [('all',v),('omit_common',v[~((v.a=='artibeus_lituratus')&(v.b=='carollia_perspicillata'))]),('dyad_equal',v)]:
  def avg(x):
   if name=='dyad_equal':return x.groupby(['a','b','f1','f2']).mean(numeric_only=True).groupby(level=[0,1]).mean()
   return aggregate(x)
  x=avg(b);j=avg(b[b.stable==1])
  out.append([m,name,len(x),len(j),x.stable.mean(),x.conserved.mean(),x.correct_both.mean(),j.change.mean(),j.magnitude.mean(),j.error.mean(),j.direction.mean()])
rob=pd.DataFrame(out,columns='model set units stable_units stable predicted correct_both change magnitude error direction'.split())
print(rob.round(4).to_string(index=False))
rob.to_csv('weighting.csv',index=False)
# Simulate counts in each pair of held forests. Only marginal expectations
# across folds, no confidence interval treating overlapping edges as iid.
rng=np.random.default_rng(20261223)
d=sample(5); rows=[]
for (f,g),v in e.query('model=="joint"').groupby(['f1','f2']):
 b=d[d.f.isin([f,g])].copy().reset_index(drop=True)
 a=d[~d.f.isin([f,g])]
 for m in ['fixed','joint']:
  q=fit(a,b,'split10',m,.1)[0]
  r=b.r.values[:,None];n=b.total.values[:,None].astype(int)
  prob=q[:,None]*r/(1-q[:,None]+q[:,None]*r)
  for rho in [0,.02,.1]:
   p=prob if rho==0 else rng.beta(prob*(1/rho-1),(1-prob)*(1/rho-1),size=(len(q),2000))
   u=rng.binomial(n,p,size=(len(q),2000))
   z=u/(u+(n-u)*r)
   for (p1,p2),panel in v.groupby(['p1','p2']):
    def gap(f,p):
     index=b[(b.f==f)&(b.p==p)].reset_index().set_index('key')['index']
     return z[index.loc[panel.a]]-z[index.loc[panel.b]]
    x=gap(f,p1);y=gap(g,p2)
    ok=x*y>1e-10;nt=abs(x*y)>1e-10
    def metric(x,w):return np.nanmean(np.divide((x*w).sum(0),w.sum(0),out=np.full(2000,np.nan),where=w.sum(0)>0))
    rows.append([f,g,m,rho,metric(ok,nt),metric(abs(abs(x)-abs(y)),ok)])
a=pd.DataFrame(rows,columns='f g model rho agreement change'.split())
s=a.groupby(['model','rho','f','g']).mean().groupby(level=[0,1]).mean()
s.to_csv('sampling.csv');print(s)

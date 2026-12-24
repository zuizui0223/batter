from balance import *
def contrasts(a):
 y,X,B,V,info,_=design(a,['G_d30','D_gap7'])
 s=a.drop_duplicates('f')
 r=s.G_d30.corr(s.D_gap7)
 h=np.eye(6)
 L=np.array([h[1],h[4],(h[1]+h[4])*np.sqrt((1+r)/2),(h[1]-h[4])*np.sqrt((1-r)/2)])
 return y,X,B,V,L,info[-1]
fields=['density','gap','shared','difference']
def simulate(i):
 rng=np.random.default_rng(20261224+i)
 y,X,B,V,L,n=contrasts(panel(metrics()))
 b,G,*_=reml(y,X,B,V)
 H=L[i:i+1] if i<4 else L[:2]
 def stat(b,G):
  v=H@b
  return v@np.linalg.solve(H@G@H.T,v)
 obs=stat(b,G)
 X0=X@null_space(H).copy()
 beta,_,_,cov=reml(y,X0,B,V)
 sims=(X0@beta)[:,None]+np.linalg.cholesky(cov)@rng.standard_normal((len(y),1999))
 exceed=0
 for yy in sims.T:
  est,A,*_=reml(yy,X,B,V)
  exceed+=int(stat(est,A)>=obs)
 return [(fields+['omnibus'])[i],obs,exceed,(1+exceed)/2000]
if __name__=='__main__':
 import multiprocessing as mp
 rows=[]
 for sc in ['primary']:
  a=panel(metrics())
  for omit in ['none']+(list(a.f.unique()) if sc=='primary' else []):
   y,X,B,V,L,n=contrasts(a[a.f!=omit])
   b,G,*_=reml(y,X,B,V)
   for name,l in zip(fields,L):
    se=np.sqrt(l@G@l);ci=t.ppf(.975,n-1)*se
    rows.append([sc,omit,name,l@b,se,l@b-ci,l@b+ci])
 r=pd.DataFrame(rows,columns='scenario excluded component beta se lo hi'.split())
 r.to_csv('balanced_components.csv',index=False)
 print(r.head(4).round(4),flush=True)
 with mp.get_context('spawn').Pool(5) as pool:
  s=pd.DataFrame(pool.map(simulate,range(5)),columns=['test','wald','exceed','p'])
 s['holm_pair']=np.nan
 for i in [0,2]:
  ix=s.p.iloc[i:i+2].sort_values().index
  s.loc[ix,'holm_pair']=np.maximum.accumulate(s.p.loc[ix].values*[2,1]).clip(0,1)
 s.to_csv('balanced_simulation.csv',index=False)
 print(s)

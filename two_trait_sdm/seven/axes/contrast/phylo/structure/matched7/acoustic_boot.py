from acoustic import *
def simulate(i):
 rng=np.random.default_rng(803129+i)
 y,X,B,V,fields,_=arrays(sample())
 m=calls[i] if i<3 else 'joint'
 A=X[:,indices(fields,m,2)]
 H=np.eye(A.shape[1])[2:5]
 if i<3:H=H[:1]
 elif i<6:H=H[[i-3]]
 elif i==7:
  v=np.linalg.lstsq(X[:,2:5],X[:,5],rcond=None)[0]
  assert np.allclose(X[:,2:5]@v,X[:,5])
  H=null_space(v[None,:]).T@H
 b,G,*_=reml(y,A,B,V)
 def stat(b,G):
  v=H@b
  return v@np.linalg.solve(H@G@H.T,v)
 obs=stat(b,G)
 X0=A@null_space(H)
 beta,_,_,cov=reml(y,X0,B,V)
 sims=(X0@beta)[:,None]+np.linalg.cholesky(cov)@rng.standard_normal((len(y),1999))
 exceed=0
 for yy in sims.T:
  est,P,*_=reml(yy,A,B,V)
  exceed+=int(stat(est,P)>=obs)
 return [m,(calls+calls+['any','beyond_pc1'])[i],len(H),obs,exceed,(1+exceed)/2000]
if __name__=='__main__':
 import multiprocessing as mp
 with mp.get_context('spawn').Pool(6) as pool:
  s=pd.DataFrame(pool.map(simulate,range(8)),columns='model trait df wald exceed p'.split())
 s['holm']=np.nan
 for i in [0,3]:
  ix=s.p.iloc[i:i+3].sort_values().index
  s.loc[ix,'holm']=np.maximum.accumulate(s.p.loc[ix].values*[3,2,1]).clip(0,1)
 s.to_csv('acoustic_boot.csv',index=False)
 print(s)

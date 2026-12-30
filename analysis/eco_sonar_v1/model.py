import numpy as np,pandas as pd
from scipy.sparse import csr_matrix
from scipy.stats import t as student
tr=np.load('../environmental_ou_v1/trees.npz')
r=np.load('ranges.npz');c=pd.read_csv('cells.csv');d=pd.read_csv('legend.csv')
s=pd.read_csv('../sonar_climate_v1/warm.csv',index_col=0).loc[r['keys']].join(pd.read_csv('../sonar_climate_v1/diet.csv',index_col=0))
A=csr_matrix(r['mask'].astype(float));assert np.array_equal(c.id,r['ids'])
B=pd.get_dummies(d.BIOME_NUM,dtype=float).values
def ratio(u,v):return np.divide(u,v,out=np.zeros_like(u,dtype=float),where=v>0)
def overlay(mode):
 ids=np.load('points.npz')['ids'];ids=ids if mode!='center' else ids[:,12:13]
 i,j=np.where((ids>=0)&(d.ECO_ID.values[ids]>0))
 W=csr_matrix((np.ones(len(i)),(i,ids[i,j])),shape=(len(c),len(d)))
 if mode!='land':W=W.multiply(1/np.maximum(1,W.sum(axis=1).A)).tocsr()
 w=W.sum(axis=1).A1;M=(A@W).toarray()
 print(mode,'cells',sum(w>0),'ecos',sum(M.sum(0)>0),'min range coverage',np.min(ratio(A@(w>0).astype(float),s.cells.values)))
 Z=s.copy();Z['logsize']=np.log(Z.cells)
 Z['coverage_eco']=ratio(A@(w>0).astype(float),s.cells.values)
 U=ratio(M,M.sum(1)[:,None]);V=U@B
 Z['desert']=V[:,12];Z['moist']=V[:,0];Z['savanna']=V[:,6]
 Z['forest']=V[:,:6].sum(1)+V[:,13]
 Z['biome']=V.argmax(1)+1;Z['ecoregion']=d.ECO_NAME.values[U.argmax(1)]
 Z['n_eff']=1/(U**2).sum(1)
 for key in ['rain','RH','benefit']:
  num=c[key].fillna(0).values;den=c[key].notna().values.astype(float) if key=='rain' else c.n.values
  assert np.max(abs(ratio(A@num,A@den)-s[key].values))<.001
  N=W.T@num;D=W.T@den
  avg=ratio(N,D);b=B@ratio(B.T@N,B.T@D)
  denom=A@(w*den);assert denom.min()>0
  Z[key+'_bio']=A@((W@b)*den)/denom
  Z[key+'_eco']=A@((W@(avg-b))*den)/denom
  Z[key+'_local']=A@(w*num-(W@avg)*den)/denom
  Z[key+'_total']=A@(w*num)/denom
  assert np.allclose(Z[key+'_total'],Z[key+'_bio']+Z[key+'_eco']+Z[key+'_local'])
  Z[key+'_region']=Z[key+'_bio']+Z[key+'_eco']
 if mode=='main':
  Z.to_csv('species.csv')
  i,j=np.where(M>0)
  pd.DataFrame(dict(species=Z.index[i],eco=d.ECO_ID.values[j],share=U[i,j])).to_csv('membership.csv.gz',index=False)
  print(Z.groupby('biome')[['freq','RH','rain','benefit']].agg({'freq':['size','mean'],'RH':'mean','rain':'mean','benefit':'mean'}).round(2))
  Z.groupby('biome')[['freq','RH','rain','benefit','aspect','loading']].agg(['size','mean','median']).to_csv('biomes.csv')
 return Z[Z.coverage_eco>0]
def fit(z,tag,resp,mode):
 z=z.dropna(subset=[resp]);ix=pd.Index(tr['keys']).get_indexer(z.index);assert ix.min()>=0
 u,sig,_=np.linalg.svd(np.column_stack([np.ones(len(z)),pd.get_dummies(z[['family','realm']],dtype=float)]),full_matrices=False)
 u=u[:,sig>1e-7];p=u.shape[1];n=len(z)
 models=['rain_total','forest','moist','desert','savanna','rain_total forest','rain_total moist','rain_total desert']
 for key in ['rain','RH','benefit']:
  models+=[' '.join(key+'_'+v for v in ls) for ls in [['region','local'],['bio','eco','local']]]
 models+=['rain_bio rain_eco rain_local logsize','rain_total moist desert savanna','rain_total trees height lai']
 names=list(dict.fromkeys([resp,'mass']+' '.join(models).split()))
 U=z[names].to_numpy(float);sd=U.std(0);assert sd.min()>0
 U=(U-U.mean(0))/sd;D=np.c_[u,U]
 lams=np.linspace(0,1,21);out=[]
 for j,C in enumerate(tr['C'] if mode=='main' else tr['C'][::4]):
  e,V=np.linalg.eigh(C[np.ix_(ix,ix)]/C[0,0]);M=V.T@D
  vari=1+lams[:,None]*(e[None,:]-1);ld=np.log(vari).sum(1)
  B=M.T@(M[None,:,:]/vari[:,:,None])
  for mod in ['base']+models:
   xs=['mass']+([] if mod=='base' else mod.split())
   idx=list(range(p))+[p+names.index(x) for x in xs];k=len(idx)
   XX=B[:,idx,:][:,:,idx];Xy=B[:,idx,p];inv=np.linalg.inv(XX)
   beta=(inv@Xy[:,:,None])[:,:,0];rss=B[:,p,p]-(Xy*beta).sum(1)
   crit=n*np.log(rss/n)+ld;h=crit.argmin();aic=crit[h]+2*(k+2)*n/(n-k-3)
   if mod=='base':base=aic
   for term in xs[1:]+(['region_minus_local'] if 'rain_region' in xs else []):
    a=np.zeros(k)
    if term=='region_minus_local':
     for v,t in [('rain_region',1),('rain_local',-1)]:a[p+xs.index(v)]=t*z.rain_total.std(ddof=0)/sd[names.index(v)]
    else:a[p+xs.index(term)]=1
    b=a@beta[h];se=np.sqrt(a@inv[h]@a*rss[h]/(n-k))
    out.append([mode,tag,resp,n,j if mode=='main' else j*4,mod,term,b,se,2*student.sf(abs(b/se),n-k),base-aic,lams[h]])
 return out
if __name__=='__main__':
 out=[]
 for mode in ['main','land','center']:
  z=overlay(mode)
  out.extend(fit(z,'all','voice_low',mode))
  if mode=='main':
   for tag,a in [('insect',z[(z.diet_invertebrate_pct>=90)&z.diet_primary]),('direct',z[z.direct==1]),('aerial',z[z.foraging_group=='aerial'])]:out.extend(fit(a,tag,'voice_low',mode))
   for y in ['aspect','loading','finger','voice_long']:out.extend(fit(z,'all',y,mode))
  f=pd.DataFrame(out,columns='mode panel response n tree model term b se p gain lambda'.split())
  f.to_csv('fits.csv.gz',index=False)
  a=f.groupby(['mode','panel','response','n','model','term'],sort=False).agg(b=('b','median'),minb=('b','min'),maxb=('b','max'),p=('p','median'),gain=('gain','median')).reset_index()
  a.to_csv('results.csv',index=False)

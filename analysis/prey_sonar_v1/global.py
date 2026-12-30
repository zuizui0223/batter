from spatial import *
import rasterio,sys
from scipy.sparse import csr_matrix
from scipy.stats import t as student,false_discovery_control
sys.path.insert(0,'../sonar_climate_v1')
from physics import solve,absorption
tr=np.load('../environmental_ou_v1/trees.npz')
s=pd.read_csv('../wooded_sonar_v1/species.csv',index_col=0).loc[r['keys']]
f=rasterio.open('density.tif');t=f.transform
v=f.read(1);lon=t.c+t.a*(.5+np.arange(f.width));lat=t.f+t.e*(.5+np.arange(f.height));a,b=grid(lon,lat)
ok=np.isfinite(v)&(v>=0)&(b[:,None]>=0)&(b[:,None]<153)
ids=(360*b[:,None]+a)[ok];wt=np.broadcast_to(np.cos(np.radians(lat[:,None])),v.shape)[ok]
def bins(w):return np.bincount(ids,weights=w,minlength=S)[k]
den=bins(wt);stem=bins(wt*v[ok])/np.where(den>0,den,np.nan)
A=csr_matrix(r['mask'].astype(float))
s['stems']=(A@np.nan_to_num(stem))/(A@np.isfinite(stem).astype(float))
s['stems_coverage']=(A@np.isfinite(stem).astype(float))/(A@np.ones(len(k)))
s['cross']=(s.rain-s.rain.mean())*(s.stems-s.stems.mean())
s.to_csv('species.csv')
print(s[['freq','stems','trees','rain','agb','stems_coverage']].corr().round(3),s.stems_coverage.min(),flush=True)
s.groupby(pd.qcut(s.stems,4,labels=False))[['freq','stems','trees','rain','agb','benefit']].mean().to_csv('quartiles.csv')
T=np.load('../sonar_climate_v1/era_sample.npz')['values'].astype(float)
ii,jj=np.where(T[:,:,0]>=283.15)
def avg(x):
 n=np.bincount(jj,minlength=len(k));return np.bincount(jj,weights=x,minlength=len(k))/np.where(n>0,n,np.nan)
c=pd.DataFrame(dict(id=r['ids'],stems=stem,lon=r['lon'],lat=r['lat']))
al,ah=[absorption(f,*T[ii,jj].T) for f in [25000,50000]]
sc=[]
for budget in [40,50,60]:
 h=solve(ah,budget)
 for loss in [0,6,12]:
  l=solve(al,budget-loss)
  for cap in [3,6,10,100]:
   lo=np.minimum(l,cap)**2;hi=np.minimum(h,cap)**2
   g=avg(lo)/avg(hi)
   if budget==50:c[f'g{loss}_{cap}']=g
   sc.append([budget,loss,cap,np.isfinite(g).sum(),np.nanmedian(g),np.mean(g[np.isfinite(g)]>1.000001),np.nanmedian(avg(lo-hi))])
c['low']=avg(solve(al));c['high']=avg(solve(ah));c.to_csv('cells.csv.gz',index=False)
pd.DataFrame(sc,columns='budget loss cap cells median_ratio share_benefit delta_R2'.split()).to_csv('scenario.csv',index=False)
def fit(z,tag,resp,mode,j):
 z=z.dropna(subset=[resp]);ix=pd.Index(tr['keys']).get_indexer(z.index);assert ix.min()>=0
 u,sig,_=np.linalg.svd(np.column_stack([np.ones(len(z)),pd.get_dummies(z[['family','realm']],dtype=float)]),full_matrices=False)
 u=u[:,sig>1e-7];p=u.shape[1];n=len(z)
 models=["stems","rain stems","RH stems","trees stems","rain trees stems","rain agb stems","rain stems cross"]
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
   for term in xs[1:]:
    a=np.zeros(k);a[p+xs.index(term)]=1
    b=a@beta[h];se=np.sqrt(a@inv[h]@a*rss[h]/(n-k))
    out.append([mode,tag,resp,n,j if mode=='main' else j*4,mod,term,b,se,2*student.sf(abs(b/se),n-k),base-aic,lams[h]])
 return out
out=[]
for tag,z in [('all',s),('insect',s[(s.diet_invertebrate_pct>=90)&s.diet_primary]),('direct',s[s.direct==1]),('aerial',s[s.foraging_group=='aerial'])]:
 out.extend(fit(z,tag,'voice_low','main',None))
f=pd.DataFrame(out,columns='mode panel response n tree model term b se p gain lambda'.split())
a=f.groupby(['panel','response','n','model','term'],sort=False).agg(b=('b','median'),lo=('b','min'),hi=('b','max'),p=('p','median'),gain=('gain','median')).reset_index()
a.to_csv('results.csv',index=False)
f.to_csv('fits.csv.gz',index=False)

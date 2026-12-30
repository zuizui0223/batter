import numpy as np,pandas as pd
from scipy.stats import t as student,false_discovery_control
from scipy.sparse import csr_matrix
tr=np.load('../environmental_ou_v1/trees.npz')
r=np.load('../sonar_climate_v1/ranges.npz')
s=pd.read_csv('../stand_sonar_v1/species.csv',index_col=0).loc[r['keys']]
c=pd.read_csv('grid.csv.gz');assert np.array_equal(c.id,r['ids'])
A=csr_matrix(r['mask'].astype(float))
def avg(v,ok):
 den=A@ok.astype(float)
 return (A@np.where(ok,v,0))/np.where(den>0,den,np.nan)
for j in ['30','50','70']:
 n=c['matched'+j];m=c['sum'+j]/n;ok=(n>=30).values
 s['cells'+j]=A@ok.astype(float)
 for name,v in [('mean',m),('spread',np.sqrt((c['sq'+j]/n-m*m).clip(lower=0))),('short',c['short'+j]/n),('frac',c['wood'+j]/c.area)]:s[name+j]=avg(v,ok)
 s['pooled'+j]=(A@c['sum'+j].values)/np.maximum(1e-12,A@n.values)
s.to_csv('species.csv')
print(s[['cells30','cells50','cells70','mean50','short50']].describe(),flush=True)
def fit(z,tag,resp,mode,j):
 z=z.dropna(subset=[resp]);ix=pd.Index(tr['keys']).get_indexer(z.index);assert ix.min()>=0
 u,sig,_=np.linalg.svd(np.column_stack([np.ones(len(z)),pd.get_dummies(z[['family','realm']],dtype=float)]),full_matrices=False)
 u=u[:,sig>1e-7];p=u.shape[1];n=len(z)
 models=[prefix+x+j for prefix in ["","rain trees ","RH trees ","rain trees agb "] for x in ["mean","short","spread","pooled"]]+["rain trees","rain rh mean"+j]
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
for tag,z,j in [('all',s,'50'),('loose',s,'30'),('strict',s,'70'),('common50',s[s.cells70>=10],'50'),('common70',s[s.cells70>=10],'70'),('direct',s[s.direct==1],'50'),('insect',s[(s.diet_invertebrate_pct>=90)&s.diet_primary],'50'),('aerial',s[s.foraging_group=='aerial'],'50')]:
 for y in (['voice_low','voice_long','aspect','loading','finger'] if tag=='all' else ['voice_low']):
  out.extend(fit(z[z['cells'+j]>=1],tag,y,'main',j))
f=pd.DataFrame(out,columns='mode panel response n tree model term b se p gain lambda'.split())
a=f.groupby(['panel','response','n','model','term'],sort=False).agg(b=('b','median'),lo=('b','min'),hi=('b','max'),p=('p','median'),gain=('gain','median')).reset_index()
a.to_csv('results.csv',index=False)
f.to_csv('fits.csv.gz',index=False)

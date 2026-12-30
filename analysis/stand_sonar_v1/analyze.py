import numpy as np,pandas as pd
from scipy.stats import t as student,false_discovery_control
from scipy.sparse import csr_matrix
tr=np.load('../environmental_ou_v1/trees.npz')
r=np.load('../sonar_climate_v1/ranges.npz')
s=pd.read_csv('../eco_sonar_v1/species.csv.gz',index_col=0).loc[r['keys']]
c=pd.read_csv('structure.csv.gz').merge(pd.read_csv('biomass.csv.gz'),on='id',validate='1:1')
assert np.array_equal(r['ids'],c.id)
s=s['family realm freq mass direct voice_low voice_long aspect loading finger rain RH trees height lai diet_invertebrate_pct diet_primary foraging_group benefit'.split()].copy()
c['agb']=c[['agb2015','agb2020','agb2024']].mean(axis=1)
A=csr_matrix(r['mask'].astype(float))
ids=np.load('../eco_sonar_v1/points.npz')['ids'];d=pd.read_csv('../eco_sonar_v1/legend.csv')
i,j=np.where((ids>=0)&(d.ECO_ID.values[ids]>0))
W=csr_matrix((np.ones(len(i)),(i,ids[i,j])),shape=(len(c),len(d)))
W=W.multiply(1/np.maximum(1,W.sum(axis=1).A)).tocsr()
B=pd.get_dummies(d.BIOME_NUM,dtype=float).values
forest=(W@B)[:,:6].sum(1)>=.5
valid=c.agb.notna().values&(c.n.values>=30)
def mean(v,ok):
 den=A@ok.astype(float)
 return (A@np.where(ok,v,0))/np.where(den>0,den,np.nan)
s['support']=(A@valid.astype(float))/s.index.map(dict(zip(s.index,A@np.ones(len(c))))).to_numpy()
for x in 'agb agb2015 agb2020 agb2024 alt rh sd low tall'.split():
 s[x]=mean(c[x],valid);s[x+'_forest']=mean(c[x],valid&forest)
s['forest_cells']=A@(valid&forest).astype(float)
s['agb_all']=mean(c.agb,c.agb.notna().values)
for x in ['agb','sd','rh']:
 v=c[x].fillna(0).values
 den=W.T@valid.astype(float);num=W.T@(valid*v)
 m=num/np.maximum(den,1e-15);b=B@((B.T@num)/np.maximum(B.T@den,1e-15))
 ok=valid&(W.sum(1).A1>0)
 for suf,val in [('bio',W@b),('eco',W@(m-b)),('local',v-W@m)]:s[x+'_'+suf]=mean(val,ok)
s.to_csv('species.csv')
print(s[['support','agb','rh','sd','low','tall','forest_cells']].describe().round(2),flush=True)
print(s[['freq','agb','rain','RH','rh','sd','trees','lai']].corr().round(2),flush=True)
q=s.groupby(pd.qcut(s.agb,4,labels=False))[['freq','agb','rh','sd','rain','RH','benefit']].mean();q.to_csv('quartiles.csv');print(q.round(2),flush=True)
def fit(z,tag,resp,mode):
 z=z.dropna(subset=[resp]);ix=pd.Index(tr['keys']).get_indexer(z.index);assert ix.min()>=0
 u,sig,_=np.linalg.svd(np.column_stack([np.ones(len(z)),pd.get_dummies(z[['family','realm']],dtype=float)]),full_matrices=False)
 u=u[:,sig>1e-7];p=u.shape[1];n=len(z)
 models=['rain','RH','agb','rh','sd','low','tall','rain agb','RH agb','rain rh','rain sd','rain low','rain tall','rain rh sd','rain agb rh sd','rain trees lai agb','agb_bio agb_eco agb_local','rh_bio rh_eco rh_local','sd_bio sd_eco sd_local','rain agb_bio agb_eco agb_local','rain sd_bio sd_eco sd_local','rain agb_all','rain agb2015','rain agb2020','rain agb2024','rain alt']
 if tag=='forested':models+=['agb_forest','rain agb_forest','rain rh_forest sd_forest']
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
out=[]
for tag,z in [('all',s),('direct',s[s.direct==1]),('insect',s[(s.diet_invertebrate_pct>=90)&s.diet_primary]),('forested',s[s.forest_cells>=10]),('aerial',s[s.foraging_group=='aerial'])]:
 for y in (['voice_low','voice_long','aspect','loading','finger'] if tag=='all' else ['voice_low']):
  out.extend(fit(z,tag,y,'main'))
  f=pd.DataFrame(out,columns='mode panel response n tree model term b se p gain lambda'.split())
  a=f.groupby(['panel','response','n','model','term'],sort=False).agg(b=('b','median'),lo=('b','min'),hi=('b','max'),p=('p','median'),gain=('gain','median')).reset_index()
  a.to_csv('results.csv',index=False)
f.to_csv('fits.csv.gz',index=False)

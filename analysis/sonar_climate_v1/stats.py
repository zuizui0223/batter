import numpy as np,pandas as pd
from scipy.stats import t as student
from pathlib import Path
tr=np.load('../environmental_ou_v1/trees.npz')
Z=pd.read_csv('warm.csv',index_col=0).join(pd.read_csv('diet.csv',index_col=0))
Z['veg']=Z[['trees','height','lai']].apply(lambda x:(x-x.mean())/x.std()).mean(axis=1)
Z['inv']=Z.diet_invertebrate_pct
Z['logcells']=np.log(Z.cells)
Z['diversity']=np.load('ranges.npz')['mask'].astype(float)@np.load('ranges.npz')['mask'].sum(0)/Z.cells
for tag in ['night','2015','2020','2024']:
 if Path(tag+'.csv').exists():Z[tag]=pd.read_csv(tag+'.csv',index_col=0).loc[Z.index].benefit
for f,g in [(20,40),(30,60),(40,80)]:
 Z['adv'+str(f)]=Z['range'+str(f)]-Z['range'+str(g)]
for tag in ['weak','strong','small']:Z[tag+'adv']=Z[tag+'25']-Z[tag+'50']
def subsets(z):
 return dict(all=z,direct=z[z.direct==1],insect=z[(z.inv>=90)&z.diet_primary],aerial=z[z.foraging_group=='aerial'],prey=z.dropna(subset=['beetles','moths','flies']),broad=z[z.diet_primary])
def regress():
 results=[]
 for tag,z in subsets(Z).items():
  ix=pd.Index(tr['keys']).get_indexer(z.index);assert ix.min()>=0
  controls=np.column_stack([np.ones(len(z)),pd.get_dummies(z[['family','realm']],dtype=float)])
  u,s,_=np.linalg.svd(controls,full_matrices=False);u=u[:,s>1e-7]
  mods=['rain','benefit','veg','rain benefit','rain veg','rain benefit veg','rain trees height lai','rain T RH P','rain benefit veg diversity']
  if tag=='all':
   mods+=['T RH P','excess','vapor','RH','trees height lai','rain benefit trees height lai','rain cold_winter season','rain logcells','rain trees height lai cold_winter season']+ [k for k in ['adv20','adv30','adv40','night','2015','2020','2024','weakadv','strongadv','smalladv'] if k in z]
  if tag=='prey':mods+=['rain beetles moths flies','rain benefit veg beetles moths flies','beetles moths flies']
  if tag=='broad':mods+=['rain inv','rain benefit veg inv']
  names=list(dict.fromkeys(['mass','voice_low']+' '.join(mods).split()))
  U=z[names].to_numpy(float);assert np.isfinite(U).all()
  U=(U-U.mean(0))/U.std(0);D=np.c_[u,U];p=u.shape[1]
  n=len(z);lams=np.linspace(0,1,21)
  for j,C in enumerate(tr['C']):
   C=C[np.ix_(ix,ix)]/C[0,0]
   e,V=np.linalg.eigh(C);M=V.T@D
   vari=1+lams[:,None]*(e[None,:]-1);ld=np.log(vari).sum(1)
   B=M.T@(M[None,:,:]/vari[:,:,None])
   for mod in ['base']+mods:
    xs=[] if mod=='base' else mod.split()
    idx=list(range(p+1))+[p+names.index(x) for x in xs];k=len(idx)
    XX=B[:,idx,:][:,:,idx];Xy=B[:,idx,p+1]
    inv=np.linalg.inv(XX);beta=(inv@Xy[:,:,None])[:,:,0]
    rss=B[:,p+1,p+1]-(Xy*beta).sum(1)
    crit=n*np.log(rss/n)+ld;h=crit.argmin();aic=crit[h]+2*(k+2)*n/(n-k-3)
    se=np.sqrt(np.diag(inv[h])*rss[h]/(n-k))
    for l,name in enumerate(['mass']+xs,p):
     b=beta[h,l];pv=2*student.sf(abs(b/se[l]),n-k)
     results.append([tag,n,j,mod,name,lams[h],aic,b,se[l],pv])
 f=pd.DataFrame(results,columns='panel n tree model term lambda aicc beta se p'.split());f['gain']=f.groupby(['panel','tree']).aicc.transform('first')-f.aicc
 f.to_csv('fits.csv.gz',index=False)
 s=f.groupby(['panel','n','model','term'],sort=False).agg(b=('beta','median'),lo=('beta','min'),hi=('beta','max'),p=('p','median'),gain=('gain','median'),lam=('lambda','median'),negative=('beta',lambda x:(x<0).sum())).reset_index()
 s.to_csv('stats.csv',index=False)
 print(s[(s.panel=='all')&(s.term!='mass')].round(3).to_string(index=False))
if __name__=='__main__':regress()

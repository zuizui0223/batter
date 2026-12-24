from latent import *
from scipy.stats import norm,rankdata
from scipy.linalg import null_space
from scipy.signal import fftconvolve
import sys
E=pd.read_csv(root/'pc7_dyads.csv')
lookup=pd.MultiIndex.from_frame(a[['f','p','key']])
def loc(k,j):
 i=lookup.get_indexer(pd.MultiIndex.from_frame(E[['f'+j,'p'+j,k]]))
 assert i.min()>=0
 return i
i1,i2,j1,j2=[loc(k,j) for k,j in [('a','1'),('b','1'),('a','2'),('b','2')]]
def delta(t):return abs(t[...,j1]-t[...,j2])-abs(t[...,i1]-t[...,i2])
assert np.allclose(delta(a.q.values),E.delta)
st=E.stable.eq(1).values
def weights(tab):
 u=tab.copy()
 u['k']=1/u.groupby(['f1','f2','p1','p2']).a.transform('size')
 u['k']/=u.groupby(['f1','f2']).k.transform('sum')
 return (u.k/u.k.sum()).values
w=weights(E[st]);wa=weights(E)
assert np.isclose(abs(E.delta.values[st])@w,.27810740746575396)
def diag(mat):
 if np.ptp(mat)==0:return np.nan,np.nan
 x=mat.reshape(8,-1)
 def rh(u):
  t=norm.ppf((rankdata(u).reshape(u.shape)-.375)/(u.size+.25))
  return np.sqrt((t.shape[1]-1)/t.shape[1]+t.mean(1).var(ddof=1)/t.var(1,ddof=1).mean())
 rhat=max(rh(x),rh(abs(x-np.median(x))))
 z=x-x.mean(1)[:,None]
 ac=fftconvolve(z,z[:,::-1],axes=1)[:,x.shape[1]-1:].mean(0)
 ac/=ac[0]
 pair=ac[:len(ac)//2*2].reshape(-1,2).sum(1)
 eff=x.size/max(1,2*np.minimum.accumulate(pair).clip(0).sum()-1)
 return rhat,eff
def quant(x):
 return np.percentile(x,[2.5,50,97.5])
def discrepancy(k,rho):
 # fixed precision proxy. Project smoothed log odds off species and panel effects.
 wt=np.sqrt(n/(1+(n-1)*rho))
 Q=null_space((np.c_[S,P]*wt[:,None]).T)
 e=(np.log((k+.5)/(n-k+.5))-off)*wt@Q
 return (e*e).sum(-1)
results=[];check=[];pair=[];components=[];sdcheck=[]
def analyse(model,rho,seed):
 rng=np.random.default_rng(seed)
 mat=np.load(file(model,rho))['draw'].astype(float)
 x=mat.reshape(-1,mat.shape[-1]);X=design(model)
 b=x[:,1:1+X.shape[1]]
 eta=b@X.T+x[:,1+X.shape[1]:][:,idx]
 q=expit(eta)
 beta=x[:,33] if model not in ['free','control','constant'] else np.zeros(len(x))
 def add(name,t,thresh=0):
  results.append([model,rho,name,*quant(t),(t>thresh).mean(),thresh,*diag(t.reshape(mat.shape[:2]))])
 add('cell_sd',x[:,0],.3)
 if model not in ['free','control','constant']:
  add('PC1_by_density',beta)
  add('PC1_by_trough',x[:,32])
  add('digit_by_density',x[:,28])
  add('mass_by_density',x[:,29])
 panel=b[:,16:27]@(2*P.values.T)
 centered=expit(eta-panel+panel.mean(1)[:,None])
 # Stable subset is fixed by original observations throughout.
 effect=delta(q)
 add('spacing',abs(effect[:,st])@w)
 add('spacing_all',abs(effect)@wa)
 add('spacing_common_panel',abs(delta(centered)[:,st])@w)
 add('spacing_logit',abs(delta(eta)[:,st])@w)
 add('conservation',(((eta[:,i1]-eta[:,i2])*(eta[:,j1]-eta[:,j2]))>0)@wa)
 if model not in ['free','control','constant']:
  shift=beta[:,None]*pc*(R if model=='raw' else C)
  pred=expit(b@X.T)
  base=expit(b@X.T-shift)
  add('fixed_spacing',abs(delta(pred)[:,st])@w)
  add('fixed_no_PC1xC',abs(delta(base)[:,st])@w)
  add('conditional_PC1_shift',abs(delta(pred)[:,st]-delta(base)[:,st])@w)
  add('fixed_direction',((delta(pred)[:,st]*E.delta.values[st])>0)@w)
 if model=='full':
  for k in np.flatnonzero(st):
   v=effect[:,k];h=(eta[:,i1[k]]-eta[:,i2[k]])*(eta[:,j1[k]]-eta[:,j2[k]])>0
   pair.append([rho,*E.iloc[k][['f1','p1','f2','p2','a','b','delta']].tolist(),*quant(v),h.mean(),(v>.1).mean(),(v<-.1).mean(),(h&(v>.1)).mean(),(h&(v<-.1)).mean()])
  for i in range(len(a)):
   components.append([rho,*a.iloc[i][['f','p','key','total','q']].tolist(),y[i],*quant(q[:,i])])
 for j in range(mat.shape[-1]):
  if np.ptp(mat[:,:,j])>0:sdcheck.append([model,rho,j,*diag(mat[:,:,j])])
 pr=expit(eta+off)
 if rho:pr=rng.beta(pr*(1/rho-1),(1-pr)*(1/rho-1))
 draws=rng.binomial(n,pr)
 obs=discrepancy(y,rho);sim=discrepancy(draws,rho)
 rep=draws/(draws+(n-draws)*r)
 check.append([model,rho,obs,*quant(sim),(1+(sim>=obs).sum())/(1+len(sim)),*quant(abs(delta(rep))@wa)])
for i,(m,rh) in enumerate(configs):
 analyse(m,rh,80300+i)
out=pd.DataFrame(results,columns='model rho term lo median hi prob_gt threshold rhat ess'.split())
out.to_csv('latent_summary.csv',index=False)
pd.DataFrame(pair,columns='rho f1 p1 f2 p2 a b observed lo median hi stable expand10 contract10 stable_expand10 stable_contract10'.split()).to_csv('latent_pairs.csv',index=False)
pd.DataFrame(components,columns='rho f p key total q upper lo median hi'.split()).to_csv('latent_species.csv',index=False)
pd.DataFrame(sdcheck,columns='model rho column rhat ess'.split()).to_csv('latent_chains.csv',index=False)
chk=pd.DataFrame(check,columns='model rho obs lo median hi tail spacing_lo spacing_median spacing_hi'.split())
chk.to_csv('latent_ppc.csv',index=False)
print(out.query("term in ['cell_sd','PC1_by_density','spacing','spacing_logit'] and rho==.02").round(3).to_string(index=False))
print(chk.round(3).to_string(index=False))

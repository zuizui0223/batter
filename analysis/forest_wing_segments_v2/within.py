import numpy as np,pandas as pd
from scipy.linalg import block_diag,helmert
from scipy.stats import t,false_discovery_control
tr=np.load('subset.npz');trees=tr['C'];results=[]
bones='MC3 PP3 PD3 MC5 PP5 PD5'.split()
for axis in ['capture','acoustic']:
 b=pd.read_csv(axis+'_panel.csv',index_col=0)
 w=pd.read_csv(axis+'_matched.csv').sort_values('forest')
 Q=block_diag(*[helmert(len(g)) for k,g in w.groupby('forest')])
 Z=Q@np.eye(len(b))[b.index.get_indexer(w.bat)]
 y=Q@w.upper_share.values
 y=y/np.sqrt(y@y/len(y))
 keys=pd.Index(tr['keys']).get_indexer(b.index)
 X=(b.select_dtypes('number')-b.select_dtypes('number').mean())/b.select_dtypes('number').std(ddof=0)
 controls=['mass','FA','voice_low']+[s for s in ['H','MX'] if b[s].nunique()>1]
 null=Z@X[controls].values;n=len(y);df=n-null.shape[1]
 for j,C in enumerate(trees):
  K=C[np.ix_(keys,keys)]/C[0,0]
  best=np.inf
  for lam in np.linspace(0,1,11):
   S=Z@(lam*K+(1-lam)*np.eye(len(b)))@Z.T
   ev,V=np.linalg.eigh(S);ev=ev.clip(0)
   u=V.T@null;v=V.T@y
   for rho in np.linspace(0,.98,50):
    a=1-rho+rho*ev
    M=u.T@(u/a[:,None])
    r=v-u@np.linalg.solve(M,u.T@(v/a))
    score=df*np.log(np.sum(r*r/a)/df)+np.log(a).sum()+np.linalg.slogdet(M)[1]
    if score<best:best=score;T=V.T/np.sqrt(a[:,None]);l=lam;h=rho
  for mod,terms in [('single',[x]) for x in bones+['MC','PP','PD','ratio']]+[('joint',[x+'3',x+'5']) for x in ['MC','PP','PD']]+[('parts',['MC','PP','PD'])]:
   A=T@Z@X[controls+terms].values;f=T@y
   coef=np.linalg.lstsq(A,f,rcond=None)[0];res=f-A@coef
   se=np.sqrt(np.diag(np.linalg.inv(A.T@A))*(res@res)/(n-A.shape[1]))
   for k,name in enumerate(terms,len(controls)):
    results.append([axis,mod,name,j,l,h,coef[k],se[k],2*t.sf(abs(coef[k]/se[k]),len(b)-1-A.shape[1])])
a=pd.DataFrame(results,columns='axis model term tree lambda rho b se p'.split())
a.to_csv('within_trees.csv.gz',index=False)
g=a.groupby(['axis','model','term']).median().drop(columns='tree').reset_index()
for model,terms in [('single',bones),('single',['MC','PP','PD']),('single',['ratio']),('joint',bones),('parts',['MC','PP','PD'])]:
 k=g.model.eq(model)&g.term.isin(terms);g.loc[k,'q']=false_discovery_control(g.loc[k,'p'])
g.to_csv('within.csv',index=False);print(g.round(4).to_string(index=False))

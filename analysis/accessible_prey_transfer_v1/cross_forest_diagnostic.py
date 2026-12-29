"""Post-primary diagnostic: guard a nearly unidentified resource-specific contrast against extrapolation."""
from pathlib import Path
import sys,pandas as pd,numpy as np
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'functional_stage_niche_v1'))
from fit import fit,logloss
# fit() standardizes inside training; add fixed SD=0.1/0.25 scale floor via explicit convex objective.
from scipy.optimize import minimize
from scipy.special import expit
d=pd.read_csv(P/'cross_forest_cases.csv')
core=[x for x in d if x.startswith('group_')]
out=[]
for held,te in d.groupby('landscape'):
 tr=d[d.landscape.ne(held)]
 for minimum in [.1,.25]:
  for lam in [.1,.5,2.]:
   f=core+['generic','relative']
   a=tr[f].to_numpy();b=te[f].to_numpy();mu=a.mean(0);sd=a.std(0);sd[sd<1e-9]=1;sd[-1]=max(sd[-1],minimum)
   a=np.column_stack((np.ones(len(tr)),(a-mu)/sd));b=np.column_stack((np.ones(len(te)),(b-mu)/sd))
   w=(1/tr.groupby('group').group.transform('size')/tr.group.nunique()).to_numpy();y=tr.y.to_numpy()
   pen=np.r_[0,np.ones(a.shape[1]-1)]
   def fun(v):
    eta=a@v
    return w@(np.logaddexp(0,eta)-y*eta)+lam/2*np.dot(pen*v,v),a.T@(w*(expit(eta)-y))+lam*pen*v
   r=minimize(fun,np.zeros(a.shape[1]),jac=True,method='L-BFGS-B',options={'ftol':1e-12,'gtol':1e-8,'maxiter':500});assert r.success
   pp=expit(b@r.x)
   for rr,v in zip(te.itertuples(),pp):out.append([held,minimum,lam,rr.group,rr.unit,rr.y,v,logloss(rr.y,v)])
z=pd.DataFrame(out,columns=['held_landscape','scale_floor','ridge','group','unit','y','p','loss'])
z.to_csv(P/'cross_forest_scale_diagnostic.csv.gz',index=False,compression={'method':'gzip','mtime':0})
z.groupby(['held_landscape','scale_floor','ridge','group']).loss.mean().reset_index().groupby(['held_landscape','scale_floor','ridge']).loss.mean().reset_index().to_csv(P/'cross_forest_scale_scores.csv',index=False)
print(pd.read_csv(P/'cross_forest_scale_scores.csv').query("ridge==0.5").to_string(index=False))

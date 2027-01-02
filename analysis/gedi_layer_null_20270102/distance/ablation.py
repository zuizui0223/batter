"""Use the exact main training and test loop with selected axes removed."""
from pathlib import Path
# This analysis uses the functions in compare.py.
import sys
from compare import *
results=[]
for f in fs:
 tr={k:v for k,v in groups.items() if k[0]!=f}
 z,R,rank,base,_,_,_=fit(f)
 A=[];Y=[];W=[]
 for (g,site,m),(i,y) in tr.items():
  a,b,x,d,c,s=frame(i,m,z)
  A.append(np.c_[x,d,c]);Y.extend(abs(y[a]-y[b]));W.extend([1/(n[g]*len(a))]*len(a))
 A=np.vstack(A);X=A[:,:-5];d=A[:,-5];c=A[:,-4:];y=np.array(Y);w=np.array(W)
 for k,rho in [('wing_only',[0,0,2,-1]),('duration_only',[0,0,-1,2]),('frequency_only',[0,0,-1,-1]),('wing_duration',[0,0,.5,.5]),('wing_frequency',[0,0,.5,-1]),('sonar_only',[0,0,-1,.5])]:
  fun=ridge(np.c_[X,dist(d,c,rho)],y,w)
  for (g,site,m),(i,v) in groups.items():
   if g!=f:continue
   a,b,x,d1,c1,s=frame(i,m,z)
   pred=np.clip(fun(np.c_[x,dist(d1,c1,rho)]),0,1)
   err=np.abs(pred-abs(v[a]-v[b]))
   score=rank(R[i]);order=np.argsort(score)
   signed=pred*np.sign(score[a]-score[b])
   delta=(np.bincount(a,signed,minlength=len(i))-np.bincount(b,signed,minlength=len(i)))/len(i)
   delta[order]=isotonic_regression(delta[order]).x
   q=np.clip(base[m]+center(delta),.01,.99)
   ref=fd(i,v);out=fd(i,q)
   results.append([g,k,err.mean(),err[s==1].mean() if s.any() else np.nan,*[abs(np.diff(ref[j]-out[j])[0]) for j in M]])
o=pd.DataFrame(results,columns='forest model gap within wing sonar joint'.split()).groupby(['model','forest']).mean()
o.to_csv('ablation.csv');print(o.groupby(level=0).mean())

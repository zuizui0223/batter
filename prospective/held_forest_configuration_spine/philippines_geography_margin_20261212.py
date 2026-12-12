"""Duco Table 2–4 geographic margin sensitivity, fractional rates not reconstructed data.
Run: python philippines_geography_margin_20261212.py (numpy/scipy).
"""
import itertools,json,numpy as np
from scipy.optimize import linprog
x=np.array([[3,0,0,0],[1827,267,542,3987],[4,1,2,4],[104,20,102,214],[28,1,39,446],[96,0,0,0],[158,86,481,1537],[0,0,3,7],[5,0,1,1],[349,231,1789,2997]])
a=x[:,[0,2]];b=x[:,[1,3]]
w=a.flatten()/a.sum();v=b.flatten()/b.sum();p=3797/a.sum();q=4187/b.sum()
out={}
for name,ww,vv in [('species_island',w,v),('island',a.sum(0)/a.sum(),b.sum(0)/b.sum()),('species',a.sum(1)/a.sum(),b.sum(1)/b.sum())]:
 r=linprog(-ww,A_eq=[vv],b_eq=[q],bounds=(0,1),method='highs')
 assert r.success
 out[name]={'tv':abs(ww-vv).sum()/2,'max_fragment':-r.fun,'observed_fragment':p,'excess':p+r.fun}
c=np.r_[np.zeros(20),1.];diff=[]
for i in range(10):
 for s in [-1,1]:
  z=np.zeros(21);z[2*i]=s;z[2*i+1]=-s;z[-1]=-1;diff.append(z)
E=np.array([np.r_[a.flatten(),0],np.r_[b.flatten(),0]])
r=linprog(c,A_ub=diff,b_ub=np.zeros(20),A_eq=E,b_eq=[3797,4187],bounds=[(0,1)]*21,method='highs')
assert r.success
out['min_max_regional_gap_unconstrained_richness']=r.fun
valid=0;best=None;best_which=None
for ua in itertools.combinations(np.flatnonzero(a.sum(1)),3):
 for ub in itertools.combinations(np.flatnonzero(b.sum(1)),1):
  bounds=[(0,1)]*21; A=diff.copy();rhs=[0]*20
  for mat,upperonly in [(a,ua),(b,ub)]:
   for i in np.flatnonzero(mat.sum(1)):
    z=np.zeros(21);z[2*i:2*i+2]=mat[i];A.append(-z);rhs.append(-1)
    if i in upperonly:
     for j in range(2):
      if mat[i,j]:bounds[2*i+j]=(1,1)
    else:A.append(z);rhs.append(mat[i].sum()-1)
  r=linprog(c,A_ub=A,b_ub=rhs,A_eq=E,b_eq=[3797,4187],bounds=bounds,method='highs')
  if r.success:
   valid+=1
   if best is None or r.fun<best.fun:best=r;best_which=(ua,ub)
assert best is not None
rates=best.x[:-1].reshape(10,2)
assert np.allclose([np.sum(a*rates),np.sum(b*rates)],[3797,4187])
out['richness_relaxation']={'feasible_patterns':valid,'tested_patterns':960,'min_max_regional_gap':best.fun,'upper_only_indices':[list(map(int,x)) for x in best_which],'fractional_witness_NOT_observed':rates.tolist()}
# Verify a deliberately hypothetical integer completion, not a reconstruction.
u=np.array([[3,0],[1825,101],[0,1],[1,0],[1,0],[96,0],[1,0],[0,1],[5,1],[0,1761]])
v2=np.array([[0,0],[254,928],[0,2],[0,1],[0,1],[0,0],[0,1],[0,2],[0,1],[0,2997]])
assert np.all((u>=0)&(u<=a)) and np.all((v2>=0)&(v2<=b))
assert (u.sum(),v2.sum())==(3797,4187)
assert ((u.sum(1)>0).sum(),((a-u).sum(1)>0).sum(),(v2.sum(1)>0).sum(),((b-v2).sum(1)>0).sum())==(10,7,8,7)
mask=(a>0)&(b>0)
out['integer_witness_NOT_observed']={'fragment_upper':u.tolist(),'reforestation_upper':v2.tolist(),'max_shared_cell_fraction_gap':float(np.max(abs(u[mask]/a[mask]-v2[mask]/b[mask])))}
print(json.dumps(out,indent=2))

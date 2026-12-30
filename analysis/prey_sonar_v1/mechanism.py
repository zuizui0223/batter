import numpy as np,pandas as pd,sys
sys.path.insert(0,'../sonar_climate_v1')
from physics import solve,absorption
from scipy.optimize import brentq
T=np.load('../sonar_climate_v1/era_sample.npz')['values'].astype(float)
i,j=np.where(T[:,:,0]>=283.15)
n=np.bincount(j,minlength=T.shape[1])
def avg(x):return (np.bincount(j,weights=x,minlength=len(n))[n>0]/n[n>0])
al,ah=[absorption(f,*T[i,j].T) for f in [25000,50000]]
h=solve(ah);ref=avg(h*h)
rows=[];best=[]
for loss in [0,6,12]:
 l=solve(al,50-loss)
 for cap in [3,6,10,100]:
  a=avg(np.minimum(l,cap)**2)/ref;b=avg(np.minimum(h,cap)**2)/ref
  for mu in np.geomspace(.003,12,151):
   d=np.exp(-mu*b)-np.exp(-mu*a)
   rows.append([loss,cap,mu,*np.percentile(d,[10,50,90])])
  good=a>b+1e-6
  opt=np.log(a[good]/b[good])/(a[good]-b[good])
  best.append([loss,cap,len(a),sum(good),np.median(opt) if len(opt) else np.nan,np.median(1-b/a)])
pd.DataFrame(rows,columns='loss cap mu p10 median p90'.split()).to_csv('probability.csv',index=False)
pd.DataFrame(best,columns='loss cap cells advantageous optimum_mu fractional_time_saving'.split()).to_csv('optimum.csv',index=False)
def delta(loss):return np.median(avg(solve(al,50-loss)**2)/ref)-1
print('loss threshold dB',brentq(delta,0,20))

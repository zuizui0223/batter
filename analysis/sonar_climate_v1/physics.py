import numpy as np
from scipy.sparse import csr_matrix
import pandas as pd
def sat(t):return 10**(-6.8346*(273.16/t)**1.261+4.6151)
def absorption(f,t,td,p):
 # Hz, K, K, Pa. Percent water vapor molar concentration.
 a=t/293.15;pr=p/101325;h=100*sat(np.minimum(td,t))/pr
 o=pr*(24+4.04e4*h*(.02+h)/(.391+h))
 n=pr*a**(-.5)*(9+280*h*np.exp(-4.17*(a**(-1/3)-1)))
 return 8.686*f*f*(1.84e-11*np.sqrt(a)/pr+a**(-2.5)*(.01275*np.exp(-2239.1/t)/(o+f*f/o)+.1068*np.exp(-3352/t)/(n+f*f/n)))
def solve(alpha,budget=50.):
 # 40 log10(r) + 2 alpha r = budget
 r=10**(budget/40)/(1+alpha)
 for _ in range(7):
  r=r-(40*np.log10(r)+2*alpha*r-budget)/(40/np.log(10)/r+2*alpha)
 return r
def sonar(alpha,budget=50.):
 grid=np.arange(0,30.0002,.0002)
 assert np.max(alpha)<30
 r=solve(grid,budget);u=alpha*5000;i=u.astype(int)
 return r[i]+(u-i)*(r[i+1]-r[i])
def process():
 R=np.load('ranges.npz');Z=pd.read_csv('../environmental_ou_v1/panel.csv',index_col=0).loc[R['keys']].copy()
 Z['freq']=np.exp(-Z.voice_low)
 W=np.load('era_sample.npz');years=W['years'];T=W['values'].astype(float);A=csr_matrix(R['mask'].astype(float))
 Z['cells']=A@np.ones(A.shape[1])
 Z['land_cells']=A@(W['km']<=100).astype(float)
 f0=np.unique(np.r_[np.geomspace(8,210,41),20.,25.,30.,40.,50.,60.,80.])
 for tag,sel in [('warm',T[:,:,0]>=283.15),('night',np.isfinite(T[:,:,0]))]+[(str(yr),(T[:,:,0]>=283.15)&(np.arange(len(T))[:,None]//12==j)) for j,yr in enumerate(years)]:
  idx=np.where(sel);t,td,p=T[idx].T;mask=A@sel.sum(0)
  def avg(v):return (A@np.bincount(idx[1],weights=v,minlength=A.shape[1]))/mask
  z=Z.copy();z['N']=mask;z['active_cells']=A@(sel.sum(0)>0).astype(float)
  z['T']=avg(t-273.15);z['P']=avg(p/100);z['RH']=avg(np.minimum(100,100*sat(td)/sat(t)));z['vapor']=avg(sat(np.minimum(td,t))*1013.25)
  grids=[]
  for f in f0:
   al=absorption(f*1000,t,td,p);r=sonar(al)
   assert abs(40*np.log10(r)+2*al*r-50).max()<1e-5
   vals=[avg(al),avg(r)]
   if tag=='warm':
    vals.extend([avg(sonar(al,k)) for k in (40,60)])
    # idealized small target scattering, intensity proportional to f^4 below transition
    vals.append(avg(sonar(al,50+40*np.log10(min(f/50,1.)))))
   grids.append(vals)
  grids=np.array(grids)
  def interp(k,F):return np.array([np.interp(f,f0,v) for f,v in zip(F,grids[:,k].T)])
  for k,key in enumerate(['abs','range','weak','strong','small'][:grids.shape[1]]):
   z[key]=interp(k,z.freq)
   for f in [20,25,30,40,50,60,80]:z[key+str(f)]=grids[f0==f,k][0]
  z['benefit']=z.range25-z.range50
  z['excess']=z.abs50-z.abs25
  z.to_csv(tag+'.csv');np.savez_compressed(tag+'.npz',grid=grids,f=f0)
  print(tag,z.N.min(),z.benefit.corr(z.rain),z.voice_low.corr(z.benefit),flush=True)
if __name__=='__main__':process()

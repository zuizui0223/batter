import os,sys
import numpy as np,pandas as pd
r=np.load('ranges.npz');c=pd.DataFrame({'id':r['ids'],'lon':r['lon'],'lat':r['lat']})
os.chdir('../trait_niche_evolution_v1')
def grid(b): g=np.fromfile(f'inputs/{b}.gri','<f4').reshape(47,120).astype(float); g[g<-1e30]=np.nan; return g
gx=-180+1.5+3*np.arange(120); gy=83.500007823-1.5-3*np.arange(47)
def take(g):
    P=np.argwhere(np.isfinite(g)); o=[]
    for x,y in zip(c.lon,c.lat): d=np.hypot((gx[P[:,1]]-x)*np.cos(np.radians(y)),gy[P[:,0]]-y); i=np.argsort(d)[:4]; o.append(np.nan if d[i[0]]>4 else np.average(g[P[i,0],P[i,1]],weights=1/(d[i]+.3)**2))
    return np.array(o)
c['rain']=np.sqrt(np.maximum(take(grid('bio12')),0))
os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,'../sonar_climate_v1')
from physics import sat,absorption,solve
t,d,p=np.load('../sonar_climate_v1/era_sample.npz')['values'].astype(float).transpose(2,0,1)
v=t>=283.15;c['n']=v.sum(0)
for name,x in [('RH',np.minimum(100,100*sat(d)/sat(t))),('benefit',solve(absorption(25000,t,d,p))-solve(absorption(50000,t,d,p)))]:
 c[name]=np.where(v,x,0).sum(0)
c.to_csv('cells.csv',index=False)

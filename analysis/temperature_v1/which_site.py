"""python3 which_site.py : which site altitude changes the within-region gap slope of rank7/thermal_partial.py, with temperature moved to site elevation. Forests are the units of the shuffle."""
import os,numpy as np,pandas as pd
H=os.path.dirname(os.path.abspath(__file__)); os.chdir(H+'/../voice_bone_v1/rank7'); import sys; sys.path.insert(0,'.'); sys.argv=['x']
from thermal import *
G=pd.read_csv(H+'/inputs/site_temperature.csv').set_index('landscape_id'); rng=np.random.default_rng(3); reg=blocks(E,'main')
a=L[L.f1.isin(E.index)&L.f2.isin(E.index)].copy(); a['region']=a.f1.map(reg); a=a[a.region==a.f2.map(reg)]
b=comm.loc[E.index]; b=b-b.mean(); u,s,_=np.linalg.svd(b.values,full_matrices=False); PC=pd.DataFrame({f'pc{j}':u[:,j]*s[j] for j in range(2)},index=E.index)
def slope(t,z,cols):
    w=weight(z)**.5; X=pd.concat([t.rename('t'),E[['season','npp','tree','elevation']],PC],axis=1)[['t']+cols]; x=(X.loc[z.f2].values-X.loc[z.f1].values)*w[:,None]; y=z.delta.values*100*w; r=x[:,0]-(x[:,1:]@np.linalg.lstsq(x[:,1:],x[:,0],rcond=None)[0] if cols else 0); return (r@y)/(r@x[:,0])

z=a[a.stable]; t0=E.temperature; el=E.elevation; ga=E.grid_alt; cor=lambda r:t0+r/1000*(ga-el); f=lambda t,q=z,c=[]:slope(t,q,c); R=[]
print('as used',round(f(t0),2))
for r in(4,5,5.5,6,6.5): print('lapse',r,round(f(cor(r)),2),'with controls',round(f(cor(r),z,['season','npp','tree','pc0','pc1']),2)); R.append(dict(change=f'lapse {r}',slope=f(cor(r))))
for k in E.index:
    t=t0.copy(); t[k]=cor(6)[k]; q=z[(z.f1!=k)&(z.f2!=k)]; R.append(dict(change=k,shift=cor(6)[k]-t0[k],only_this_corrected=f(t),dropped_as_used=f(t0,q),dropped_corrected=f(cor(6),q)))
R=pd.DataFrame(R); R.to_csv(H+'/results/gap_which_site.csv',index=False); print(R.round(2).to_string())

"""python3 replay_gap.py : the within-region gap slope of rank7/thermal_partial.py, with temperature moved to site elevation. Forests are the units of the shuffle."""
import os,numpy as np,pandas as pd
H=os.path.dirname(os.path.abspath(__file__)); os.chdir(H+'/../voice_bone_v1/rank7'); import sys; sys.path.insert(0,'.'); sys.argv=['x']
from thermal import *
G=pd.read_csv(H+'/inputs/site_temperature.csv').set_index('landscape_id'); rng=np.random.default_rng(3); reg=blocks(E,'main')
a=L[L.f1.isin(E.index)&L.f2.isin(E.index)].copy(); a['region']=a.f1.map(reg); a=a[a.region==a.f2.map(reg)]
b=comm.loc[E.index]; b=b-b.mean(); u,s,_=np.linalg.svd(b.values,full_matrices=False); PC=pd.DataFrame({f'pc{j}':u[:,j]*s[j] for j in range(2)},index=E.index)
def slope(t,z,cols):
    w=weight(z)**.5; X=pd.concat([t.rename('t'),E[['season','npp','tree','elevation']],PC],axis=1)[['t']+cols]; x=(X.loc[z.f2].values-X.loc[z.f1].values)*w[:,None]; y=z.delta.values*100*w; r=x[:,0]-(x[:,1:]@np.linalg.lstsq(x[:,1:],x[:,0],rcond=None)[0] if cols else 0); return (r@y)/(r@x[:,0])
full=['season','npp','tree','elevation','pc0','pc1']; part=['season','npp','tree','pc0','pc1']; out=[]
TT={'grid value as used (POWER)':E.temperature,'moved to site elevation':G['T'].reindex(E.index),'WorldClim cell':G.T_grid.reindex(E.index)}
for scope,z in(('stable pairs',a[a.stable]),('all pairs',a)):
    for nm,t in TT.items():
        for cn,cols in(('temperature alone',[]),('with controls',part),('with controls and elevation',full)):
            ob=slope(t,z,cols); nu=[]
            for _ in range(1999):
                p=t.copy()
                for g in reg.unique(): k=reg.index[reg==g]; p[k]=t[rng.permutation(k)].values
                nu.append(slope(p,z,cols))
            dl=[slope(t,z[(z.f1!=f)&(z.f2!=f)],cols) for f in E.index]; out.append([scope,nm,cn,z.held.nunique(),len(z),ob,(1+(abs(np.array(nu))>=abs(ob)).sum())/2000,min(dl),max(dl)])
o=pd.DataFrame(out,columns='scope temperature model forest_pairs rows points_per_degree p drop_min drop_max'.split()); o.to_csv(H+'/results/gap_slope.csv',index=False); print(o.round(3).to_string())
for g in reg.unique(): print(g,G.loc[reg.index[reg==g],['T','T_power']].round(1).to_dict('index'))

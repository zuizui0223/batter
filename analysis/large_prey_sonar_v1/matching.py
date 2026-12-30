from spatial import *
import itertools,sys
sys.path.insert(0,'../sonar_climate_v1')
from physics import solve,absorption
exec(open('diet.py').read().split('d=m[[')[0])
site=pd.read_csv('diet.csv').set_index('Bat_Species')
T=np.load('../sonar_climate_v1/era_sample.npz')['values'].astype(float)
ix,iy=grid(m.Longitude.values,m.Latitude.values)
ids=pd.Series(iy*360+ix,index=m.index).map(dict(zip(k,range(len(k)))))
out=[]
for col in ['freq','atlas']:
 for dim in ['width','length']:
  d=x[dim].dropna();det=o.loc[d.index,m.index].T>0
  for factor in [1/np.pi,.5,1]:
   Q=[]
   for code in site.index:
    q=[]
    samples=m.index[(m.Bat_Species==code)&(det.sum(axis=1)>0)&ids.notna()]
    for cell in ids.loc[samples].unique():
     sub=det.loc[samples[ids.loc[samples]==cell]]
     temp=T[:,int(cell)];temp=temp[temp[:,0]>=283.15]
     if not len(temp):continue
     def score(f):
      # Relative to the 50 kHz echo budget for the same target
      fc=343*factor/d.values
      loss=40*np.log10(np.minimum(1,f/fc)/np.minimum(1,50/fc))
      alpha=absorption(f*1000,*temp.T)
      return (solve(alpha[:,None],50+loss[None,:])**2).mean(0)
     rel=np.array([score(f)/score(50) for f in site[col]])
     q.extend((sub.div(sub.sum(axis=1),axis=0).values@rel.T).tolist())
    Q.append(np.mean(q,axis=0))
   Q=np.array(Q)
   for scope in ['all','myotis','noHoary']:
    idx=np.arange(7) if scope=='all' else np.where(site.index.str.startswith('MY') if scope=='myotis' else site.index!='LACI')[0]
    A=Q[np.ix_(idx,idx)]
    perm=np.array(list(itertools.permutations(range(len(A)))))
    v=A[np.arange(len(A)),perm].mean(1)
    out.append([col,dim,factor,scope,len(v),v[0],v.mean(),100*(v[0]/v.mean()-1),np.mean(v>=v[0]-1e-10)])
w=pd.DataFrame(out,columns='frequency dimension transition scope n actual expected gain_pct upper_p'.split());from scipy.stats import false_discovery_control;w['q']=w.groupby('scope').upper_p.transform(false_discovery_control);w.to_csv('matching.csv',index=False);print(w.query('scope=="all"').round(3).to_string(index=False))

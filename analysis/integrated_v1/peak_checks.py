"""python3 peak_checks.py : peak frequency from nets and sight - leaving out regions and families"""
import sys; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../voice_open_v1'))
from lib import *
X=pd.read_csv('results/no_recorder_rows.csv'); A=pd.read_csv('results/all_rows.csv')
def f(nm,d,x='peak',**k):
    r=pool(d,x,**{'n':9999,**k}); print(f"{nm[:50]:50s} k{r['k']} sp{r['species']} +{r['positive']} rho {r['rho']:+.2f} P {r['p_shuffle']:.4f}/{r['p_tree']:.4f}"); return r
r=f('nets+sight',X); print(r['regions']); f('nets+sight 3+',X,minn=3)
f('peak | mass',X,ctrl=['mass']); f('mass | peak',X,'mass',ctrl=['peak']); f('mass alone',X,'mass')
f('peak | wl',X,ctrl=['wl']); f('peak | dur',X,ctrl=['dur']); f('dur | peak',X,'dur',ctrl=['peak'])
for g in r['regions']: f('without '+g,X[X.region!=g])
for m in('Molossidae','Emballonuridae','Vespertilionidae'):
    try: f('without '+m,X[X.family!=m])
    except Exception as e: print(m,e)
f('without Molossidae+Emballonuridae',X[~X.family.isin(['Molossidae','Emballonuridae'])],minn=3)
gl=X.key.str.startswith(('nyctophilus','myotis')); f('aerial only',X[~gl])
f('nets',X[X.how=='net']); f('sight',X[X.how=='eye'])
gA=A.key.str.startswith(('nyctophilus','myotis','plecotus','barbastella'))
for k in A.kind.unique(): f(k,A[A.kind==k])
f('above|mass',A[A.kind=='above canopy'],ctrl=['mass'])
def ci(d,x,minn=4):
    p=pool(d,x,n=99,minn=minn); z=np.arctanh([v[0] for v in p['regions'].values()]); v=1.06/np.array([max(q[1]-3,1) for q in p['regions'].values()],float); w=1/v; k=len(z); m=(w*z).sum()/w.sum(); Q=(w*(z-m)**2).sum(); t2=max(0,(Q-(k-1))/(w.sum()-(w**2).sum()/w.sum())); W=1/(v+t2); m=(W*z).sum()/W.sum(); se=max(np.sqrt((W*(z-m)**2).sum()/(k-1)/W.sum()),np.sqrt(1/W.sum())); c=TD.ppf(.975,k-1); return [round(float(np.tanh(q)),2) for q in(m,m-c*se,m+c*se)]
print('ci',ci(X,'peak'),'above',ci(A[A.kind=='above canopy'],'peak'),'gap',ci(A[A.kind=='gap'],'peak'))
U=X[X.region.isin(r['regions'])&X.peak.notna()].copy(); U['kHz']=np.exp(-U.peak); U['hi']=np.where(U.y>=.5,'upper','lower')
print(U.groupby('hi').kHz.describe().round(1).to_string()); u=U.groupby('key').agg(kHz=('kHz','first'),y=('y','mean'),fam=('family','first')).sort_values('kHz'); print(u.round(2).to_string())
u['g']=pd.cut(u.kHz,[0,25,35,45,200]); print(u.groupby('g',observed=True).y.agg(['mean','count']).round(2))

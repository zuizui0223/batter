"""python3 order_check.py : order repeats between forests, tested by shuffling species once per forest (all pairs of a forest share the shuffle)."""
import numpy as np,pandas as pd
from scipy.stats import rankdata
rng=np.random.default_rng(7); D=pd.read_csv('inputs/surveys.csv')
CAP=D[D.method=='capture']; REC=D[(D.method=='acoustic')&(D.invertebrate_diet.fillna(100)>=90)&~D.high_duty&(D.landscape_id!='Greensboro')]
def r(a,b):
    a=rankdata(a);b=rankdata(b);a=a-a.mean();b=b-b.mean();return (a@b)/np.sqrt((a@a)*(b@b))
def run(d,n=1999,mn=5):
    g=d.groupby(['landscape_id','taxon_key']).q.mean().unstack(0);V=g.values;F=V.shape[1]
    pr=[(i,j,np.where(np.isfinite(V[:,i])&np.isfinite(V[:,j]))[0]) for i in range(F) for j in range(i)]
    pr=[(i,j,k) for i,j,k in pr if len(k)>=mn and np.ptp(V[k,i])>0 and np.ptp(V[k,j])>0]; w=np.array([len(k)-3 for *_,k in pr],float)
    def stat(U):
        z=[]
        for i,j,k in pr:
            a,b=U[k,i],U[k,j]; z.append(0. if np.ptp(a)==0 or np.ptp(b)==0 else np.arctanh(np.clip(r(a,b),-.97,.97)))
        return (np.array(z)*w).sum()/w.sum()
    ob=stat(V); nu=[]
    for _ in range(n):
        U=V.copy()
        for i in range(F): k=np.where(np.isfinite(V[:,i]))[0]; U[k,i]=V[rng.permutation(k),i]
        nu.append(stat(U))
    nu=np.array(nu); return dict(pairs=len(pr),rho=np.tanh(ob),null_sd=nu.std(),null_mean=nu.mean(),p=(1+(abs(nu)>=abs(ob)).sum())/(n+1))
R=pd.DataFrame([dict(group='captures',**run(CAP)),dict(group='recordings, insect-eaters',**run(REC)),dict(group='phyllostomids only, captures',**run(CAP[CAP.family=='Phyllostomidae']))]); R.to_csv('results/order_check.csv',index=False); print(R.round(4).to_string())

"""python3 bats_only.py : traits and food-plant height among fruit bats worldwide, no birds (PLAN_BATS_ONLY.md)"""
import pandas as pd,numpy as np,sys; from scipy.stats import rankdata
DB='../../database/tables/'; t=pd.read_csv(DB+'traits.csv.gz').set_index('accepted_key'); fam=pd.read_csv(DB+'species.csv.gz').set_index('accepted_key').family
s=pd.read_csv('results/bird_bat_species.csv'); s=s[s.group=='bat'].set_index('consumer'); b=pd.read_csv('inputs/stature_bats_178.csv.gz'); s['plants']=b.groupby('consumer').known.sum(); s['family']=fam.reindex(s.index)
V=dict(finger='digit3_over_digit5',mass='mass_g',loading='wing_loading_N_m2',aspect='aspect_ratio',peak='peak_frequency_khz',band='call_bandwidth_khz',dur='call_duration_ms')
for k,c in V.items(): s[k]=np.log(t[c].where(t[c]>0)).reindex(s.index)
print(s.family.value_counts(dropna=False).to_string()); print(s.groupby('family')[list(V)].count().to_string())
s.to_csv('results/bats_only_species.csv')
sys.path.insert(0,'../voice_open_v1'); import os
HB=os.getcwd()
def getcm():
    src=open('../voice_open_v1/lib.py').read().split('\n'); return src
import importlib.util as U
os.chdir('../voice_open_v1'); sp_=U.spec_from_file_location('volib','lib.py'); L=U.module_from_spec(sp_); sp_.loader.exec_module(L); os.chdir(HB); cm,back=L.cm,L.back
rk=lambda a:(lambda r:(r-r.mean())/r.std())(rankdata(a))
def rho(D,q,N=9999,seed=3):
    g=np.random.default_rng(seed); num=0; den=0; S=np.zeros(N); T=np.zeros(N); o={}
    for f,d in D.groupby('family'):
        d=d.dropna(subset=[q,'value']); n=len(d)
        if n<8: continue
        x,y=rk(d[q]),rk(d.value); r=(x*y).mean(); w=n-3; o[f]=(round(r,2),n); num+=w*np.arctanh(r); den+=w; v=d[q].values
        S+=w*np.arctanh(np.array([(x[g.permutation(n)]*y).mean() for _ in range(N)])); Lc=np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in d.index]))+1e-6*np.eye(n)); T+=w*np.arctanh(np.array([(rk(Lc@g.standard_normal(n))*y).mean() for _ in range(N)]))
    r=num/den; p=lambda z:(1+(np.abs(z/den)>=abs(r)-1e-12).sum())/(N+1); return dict(trait=q,rho=round(float(np.tanh(r)),3),P_shuffle=p(S),P_tree=p(T),P=max(p(S),p(T)),by_family=o)
for nm,D in(('all',s),('2+ plants',s[s.plants>=2]),('5+ plants',s[s.plants>=5])):
    R=pd.DataFrame([rho(D,q) for q in V]); print('\n##',nm); print(R.round(4).to_string()); 
    if nm=='all':
        R.to_csv('results/bats_only.csv',index=False); p=R.P.values[:3]; i=p.argsort(); h=np.zeros(3); m=0
        for x,y in enumerate(i): m=max(m,min(1,p[y]*(3-x))); h[y]=m
        print('MAIN Holm: finger %.3f mass %.3f loading %.3f'%tuple(h))
def ols(D,c):
    A=np.c_[np.ones(len(D)),D[c].values]; y=D.value.values; b,_,_,_=np.linalg.lstsq(A,y,rcond=None); e=y-A@b; V_=np.linalg.inv(A.T@A)*(e@e)/(len(y)-A.shape[1]); return b[1:],np.sqrt(np.diag(V_))[1:]
s['new']=(s.family=='Phyllostomidae').astype(float); print('\nmass g, quantiles'); print(np.exp(s.groupby('family').mass.quantile([0,.1,.5,.9,1])).unstack().round(0).to_string())
for nm,D in(('all',s),('mass 10-100 g',s[s.mass.between(np.log(10),np.log(100))]),('finger known',s.dropna(subset=['finger']))):
    for c in(['new'],['new','mass'],['new','finger','mass']):
        d=D.dropna(subset=c); m,e=ols(d,c); print(nm,len(d),' '.join(f'{a} {x:+.2f} (SE {y:.2f})' for a,x,y in zip(c,m,e)))
    q=D.groupby('family').value; print('   under 10 m',q.apply(lambda v:round((v<np.log(10)).mean(),2)).to_dict(),'n',q.size().to_dict(),'SD',q.std().round(2).to_dict())

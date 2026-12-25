"""Added after run.py: C with Belarus included (its landscape name was missed), tree null for C, one-plot-out for peak frequency."""
import pathlib,sys,json,numpy as np,pandas as pd
from scipy.stats import rankdata
H=pathlib.Path(__file__).resolve().parent; sys.path.insert(0,str(H.parent/'voice_bone_v1')); import common as cm
rng=np.random.default_rng(20261225); rho=lambda a,b: np.corrcoef(rankdata(a),rankdata(b))[0,1]; SP=cm.SP; D=cm.D
A=pd.read_csv(H/'results/A_species.csv'); a=A[A.forest=='Aargau'].set_index('taxon_key').G
E=[x for x in D.landscape_id.unique() if x in('Bavarian','Thayatal','Apennines','Limousin') or 'elarus' in x]; e=D[D.landscape_id.isin(E)&(D.method=='acoustic')]; u=e.groupby(['landscape_id','taxon_key']).q.mean().groupby('taxon_key').mean(); k=sorted(a.index.intersection(u.index)); x,y=a[k].values,u[k].values; o=rho(x,y)
z=np.array([rho(rng.permutation(x),y) for _ in range(9999)]); L=np.linalg.cholesky(cm.cov_of(k)+1e-8*np.eye(len(k))); t=np.array([rho(L@rng.standard_normal(len(k)),y) for _ in range(9999)])
r=dict(forests=sorted(E),species=len(k),rho=o,p_shuffle=(1+(z>=o-1e-12).sum())/1e4,p_tree=(1+(t>=o-1e-12).sum())/1e4,leave_one_species=[min(v:=[rho(np.delete(x,i),np.delete(y,i)) for i in range(len(k))]),max(v)]); print(r); json.dump(r,open(H/'results/C_gap_vs_height.json','w'),default=float,indent=1); print(pd.DataFrame(dict(G_aargau=x,upper_elsewhere=y),index=k).round(2).to_string())
C=pd.read_csv(H/'inputs/cells.csv'); C=C[(C.forest=='Belarus')&(C.height=='low')]
for tr,s in (('peak frequency',-SP.lp),('bandwidth',SP.lb)):
    for p in ['none']+sorted(set(C['plot'])):
        g=C[C['plot']!=p].groupby(['taxon_key','structure']).agg(n=('count','sum'),e=('nights','sum')).unstack('structure'); G=(g['n']/g['e']); G=(G['gap']/(G['gap']+G['closed']))[g['n'].sum(axis=1)>=5]; v=s.reindex(G.index); m=v.notna(); print(tr,'without',p,int(m.sum()),round(rho(v[m],G[m]),2))

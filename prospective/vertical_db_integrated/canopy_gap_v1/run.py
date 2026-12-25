"""python3 run.py  -> results/. Reads inputs/cells.csv and ../voice_bone_v1/ (traits, tree, survey table)."""
import pathlib,sys,json,numpy as np,pandas as pd
from scipy.stats import spearmanr,rankdata
H=pathlib.Path(__file__).resolve().parent; V=H.parent/'voice_bone_v1'; sys.path.insert(0,str(V)); import common as cm
rng=np.random.default_rng(20261225); C=pd.read_csv(H/'inputs/cells.csv'); SP=cm.SP; SP['pfn']=-SP.lp; N=9999
def share(c,minrec,height='low'):
    d=c[(c.height==height)]; r=d.groupby(['forest','taxon_key','structure']).agg(n=('count','sum'),e=('nights','sum')).unstack('structure'); n=r['n']; rate=n/r['e']
    o=pd.DataFrame(dict(gap_n=n['gap'],closed_n=n['closed'],G=rate['gap']/(rate['gap']+rate['closed']))).reset_index(); return o[(o.gap_n+o.closed_n)>=minrec]
rho=lambda a,b: np.corrcoef(rankdata(a),rankdata(b))[0,1]
def testA(c,trait='lb',minrec=5,n=N,p=True):
    d=share(c,minrec); d['x']=d.taxon_key.map(SP[trait]); d=d.dropna(subset=['x']); S=np.unique(d.taxon_key); si=pd.Index(S).get_indexer(d.taxon_key); f=d.forest.values; G=d.G.values; F=[k for k in np.unique(f) if (f==k).sum()>=3]
    st=lambda v:np.array([rho(v[si[f==k]],G[f==k]) for k in F]); v=SP[trait].reindex(S).values; o=st(v); r=dict(trait=trait,minrec=minrec,species=len(S),mean_rho=o.mean(),**{f'rho_{k}':x for k,x in zip(F,o)},**{f'n_{k}':int((f==k).sum()) for k in F})
    if p:
        L=np.linalg.cholesky(cm.cov_of(S)+1e-8*np.eye(len(S))); a=np.array([st(rng.permutation(v)) for _ in range(n)]); b=np.array([st(L@rng.standard_normal(len(S))) for _ in range(n)]); P=lambda z,t:(1+(z>=t-1e-12).sum())/(n+1)
        r.update(p_shuffle=P(a.mean(1),o.mean()),p_tree=P(b.mean(1),o.mean()),**{f'p_shuffle_{k}':P(a[:,i],o[i]) for i,k in enumerate(F)},**{f'p_tree_{k}':P(b[:,i],o[i]) for i,k in enumerate(F)})
    return r,d
main,d=testA(C); print(json.dumps(main,indent=1,default=float)); d['bandwidth_khz']=np.exp(-d.x); d.drop(columns='x').sort_values(['forest','bandwidth_khz']).to_csv(H/'results/A_species.csv',index=False); print(d.sort_values(['forest','bandwidth_khz']).to_string())
sens=[main]+[testA(C,minrec=m)[0] for m in (1,10)]+[testA(C,trait='pfn',minrec=5)[0]]; print(pd.DataFrame(sens).round(4).T.to_string()); pd.DataFrame(sens).to_csv(H/'results/A_tests.csv',index=False)
lo=[dict(left_out=s,**{k:v for k,v in testA(C[C.taxon_key!=s],p=False)[0].items() if 'rho' in k}) for s in np.unique(d.taxon_key)]+[dict(left_out='plot '+s,**{k:v for k,v in testA(C[C['plot']!=s],p=False)[0].items() if 'rho' in k}) for s in sorted(set(C[C.forest=='Belarus']['plot']))]
lo=pd.DataFrame(lo); lo.to_csv(H/'results/A_leave_one_out.csv',index=False); print(lo.round(2).to_string())
b=C[(C.forest=='Belarus')&(C.height!='mid')].copy(); b['x']=b.taxon_key.map(SP.lb); b=b.dropna(subset=['x']); b['w']=b['count']*b.x; g=b.groupby(['plot','structure','height'])[['count','w']].sum(); m=(g.w/g['count']).unstack('height'); n=g['count'].unstack('height'); B=(m.high-m.low).unstack('structure'); B['min_records']=n.min(axis=1).unstack('structure').min(axis=1); B['admitted']=B.min_records>=5; B.to_csv(H/'results/B_belarus_layers.csv'); print(B.round(2).to_string())
D=cm.D; e=D[(D.region=='Europe')&(D.landscape_id!='Aargau')&(D.method=='acoustic')] if 'region' in D else D[D.landscape_id.isin(['Bavarian','Thayatal','Belarus_E1','Apennines','Limousin'])]; u=e.groupby(['landscape_id','taxon_key']).q.mean().groupby('taxon_key').mean(); a=d[d.forest=='Aargau'].set_index('taxon_key').G; k=a.index.intersection(u.index); 
if len(k)>=4:
    x,y=a[k].values,u[k].values; o=rho(x,y); z=np.array([rho(rng.permutation(x),y) for _ in range(N)]); r=dict(species=len(k),rho=o,p_shuffle=(1+(z>=o-1e-12).sum())/(N+1),forests=sorted(set(e.landscape_id))); print(r); json.dump(r,open(H/'results/C_gap_vs_height.json','w'),default=float)

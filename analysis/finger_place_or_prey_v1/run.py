"""python3 run.py > results/log.txt : see PLAN.md"""
import os,sys,io,contextlib; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'../voice_open_v1'))
with contextlib.redirect_stdout(io.StringIO()): from lib import cm,back
os.chdir(HERE); import numpy as np,pandas as pd; rng=np.random.default_rng(37); NB=9999; T='../../database/tables/'; pd.set_option('display.width',200)
D=pd.read_csv('../digit_decomposition_v1/traits_direct.csv').set_index('accepted_key'); D=D.dropna(subset=['d3_rel','d5_rel']); f=pd.read_csv(T+'foraging.csv.gz',low_memory=False); t=pd.read_csv(T+'traits.csv.gz').set_index('accepted_key'); C=f[f.source=='Castillo-Figueroa 2020'].drop_duplicates('accepted_key').set_index('accepted_key').value; D['cf']=C; TR={'third finger / forearm':D.d3_rel,'fifth finger / forearm':D.d5_rel,'third / fifth':D.ratio}
def ktree(sp): return np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in sp]))+1e-6*np.eye(len(sp)))
def eta(g,lab,order):
    print('\n##',lab); out={}
    for n,x in TR.items():
        y=x.reindex(g.index).dropna(); q=g[y.index]; c=pd.factorize(q)[0]; k=c.max()+1; m=np.bincount(c)
        def e(Y): Y=Y-Y.mean(1,keepdims=True); M=np.stack([Y[:,c==i].mean(1) for i in range(k)],1); return (M**2*m).sum(1)/(Y**2).sum(1)
        v=y.values; o=e(v[None])[0]; K=ktree(list(y.index)); a=e(np.array([v[rng.permutation(len(v))] for _ in range(NB)])); b=e(rng.standard_normal((NB,len(v)))@K.T); p=lambda z:(1+(z>=o-1e-12).sum())/(NB+1); mu=(k-1)/(len(v)-1); out[n]=(o,max(p(a),p(b))); G=np.exp(y.groupby(q).mean()); print('%-24s n %2d  explained %2.0f%% (corrected for group number %2.0f%%)  P shuffle %.4f tree %.4f | %s'%(n,len(v),100*o,100*max(0,(o-mu)/(1-mu)),p(a),p(b),', '.join('%s %.3f (%d)'%(i,G[i],(q==i).sum()) for i in order if i in G.index)))
    return out
g=D.cf.map({'CCF':'canopy','CUF':'understorey'}).dropna(); A=eta(g,'MAIN A same food (fruit), different place',['canopy','understorey'])
g=D.cf.map({'CUF':'fruit','CGN':'nectar','CGI':'animals','CGC':'animals','CGO':'animals'}).dropna(); B=eta(g,'MAIN B same place (understorey, clutter), different food',['fruit','nectar','animals'])
n='fifth finger / forearm'; a,b=sorted((A[n][1],B[n][1])); print('\nHolm, fifth finger: place %.4f, food %.4f'%tuple(min(1,2*a) if p==a else min(1,max(2*a,b)) for p in(A[n][1],B[n][1])))
eta(D.cf.map({'CUF':'fruit','CGI':'animals','CGC':'animals','CGO':'animals'}).dropna(),'same place, fruit against animals only',['fruit','animals']); eta(D.cf.map({'CUF':'fruit','CGN':'nectar'}).dropna(),'same place, fruit against nectar only',['fruit','nectar'])
g=D.cf.map({'BAI':'edge','UAI':'open'}).dropna(); eta(g,'flying insects, edge against open (several families)',['edge','open'])
h=f[f.source.str.startswith('AfroBaT')&f.value.astype(str).str.startswith('2')]; w=h.pivot_table(index='accepted_key',columns='attribute',values='value',aggfunc='size').notna(); q=w[w.get('feeding_strategy: Hawking',False)]; hb=pd.Series(np.select([q['foraging_habitat: Open'],q['foraging_habitat: Clutter_Edge'],q['foraging_habitat: Clutter']],['open','edge','clutter'],''),q.index); hb=hb[(hb!='')&hb.index.isin(D.index)]; print('\nAfrican hawking species with measured fingers:',hb.value_counts().to_dict()); 
if hb.value_counts().min()>=3: eta(hb,'Africa: all chase flying insects, different place',['clutter','edge','open'])
# regression: net height and food together
net=pd.read_csv('../hidden_floors_v1/results/rows.csv'); net=net[net.key.map(D.family).notna()]; net['r']=net.post-net.groupby('forest').post.transform('mean'); H=net.groupby('key').r.mean(); 
def both(mask,lab):
    d=D[mask].join(H.rename('h')).dropna(subset=['h','guild']); d=d[d.guild.isin(d.guild.value_counts().index[d.guild.value_counts()>=3])]; G=pd.get_dummies(d.guild).values.astype(float); z=(d.h-d.h.mean())/d.h.std(); full=np.column_stack([G,z]); hh=np.column_stack([np.ones(len(d)),z]); K=ktree(list(d.index)); pr=lambda X:X@np.linalg.pinv(X); Pf,Pg,Ph=pr(full),pr(G),pr(hh); print('\n## %s: %d species, food kinds %s'%(lab,len(d),d.guild.value_counts().to_dict()))
    for n,x in TR.items():
        v=x[d.index].values; r=lambda Y,P1,P0:(((Y@P1)**2).sum(1)-((Y@P0)**2).sum(1))/((Y-Y.mean(1,keepdims=True))**2).sum(1); Z=np.array([v[rng.permutation(len(v))] for _ in range(NB)]); W=rng.standard_normal((NB,len(v)))@K.T; s=[]
        for nm,P0 in(('height once food is known',Pg),('food once height is known',Ph)): o=r(v[None],Pf,P0)[0]; s.append('%s %2.0f%% (P %.4f)'%(nm,100*o,max((1+(r(Z,Pf,P0)>=o-1e-12).sum())/(NB+1),(1+(r(W,Pf,P0)>=o-1e-12).sum())/(NB+1))))
        b=np.linalg.pinv(full)@v; print('%-24s %s; slope of height %+.3f'%(n,'; '.join(s),b[-1]))
both(D.family=='Phyllostomidae','leaf-nosed bats, net height and food together'); both(D.family.notna(),'all families, net height and food together')
# size
m=np.log(t.mass_g)/3; TR={'third finger / body size':D.log_digit3_mm-m.reindex(D.index),'fifth finger / body size':D.log_digit5_mm-m.reindex(D.index)}; eta(D.cf.map({'CCF':'canopy','CUF':'understorey'}).dropna(),'A again, fingers against body mass',['canopy','understorey']); eta(D.cf.map({'CUF':'fruit','CGN':'nectar','CGI':'animals','CGC':'animals','CGO':'animals'}).dropna(),'B again, fingers against body mass',['fruit','nectar','animals'])
D[['family','guild','cf','d3_rel','d5_rel','ratio']].to_csv('results/species.csv')

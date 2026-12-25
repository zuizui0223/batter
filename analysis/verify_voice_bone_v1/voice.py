"""python3 voice.py : part A of PLAN.md"""
import os,numpy as np,pandas as pd; from scipy.stats import rankdata
H=os.path.dirname(os.path.abspath(__file__)); rng=np.random.default_rng(1740); W=pd.read_csv('../../legacy/bandwidth_v1/inputs/species_traits.csv').set_index('current_key'); D=pd.read_csv('../meta_v1/inputs/surveys.csv').drop_duplicates('taxon_key').set_index('taxon_key'); sys_path='../voice_bone_v1'
import sys; sys.path.insert(0,sys_path); import common as cm; SP=cm.SP
def tr(k,c):
    a={'v':('voice','lb',lambda r:-np.log(r.band)),'b':('bone','lr',lambda r:np.log(r.ratio))}[c]
    for f in(lambda:D[a[0]][k],lambda:SP[a[1]][k],lambda:a[2](W.loc[k])):
        try:
            x=float(f()); 
            if np.isfinite(x): return x
        except Exception: pass
    return np.nan
def gd(k):
    for f in(lambda:SP.guild[k],lambda:D.guild[k]):
        try:
            g=f(); 
            if isinstance(g,str) and g!='unknown': return g
        except Exception: pass
    return {'tadarida_aegyptiaca':'aerial','chaerephon_pumilus':'aerial','neoromicia_nana':'aerial','scotophilus_dinganii':'aerial','miniopterus_natalensis':'aerial','nycteris_thebaica':'animal_glean','nyctinomops':'aerial'}.get(k)
S=[]
L=pd.read_csv('../guild_structure_v1/results/openness_by_group.csv')
for r in L[L.region!='Kili_forest'].itertuples(): S.append(dict(set='open plots',region=r.region,k=r.species,y=r.response))
m=pd.read_csv('inputs/menzel2005_rates_aux.csv'); nm={'Lasiurus borealis / L. seminolus':'lasiurus_borealis','Pipistrellus subflavus':'perimyotis_subflavus','Nycticeius humeralis':'nycticeius_humeralis','Eptesicus fuscus':'eptesicus_fuscus','Lasiurus cinereus':'lasiurus_cinereus'}
for r in m.itertuples(): S.append(dict(set='above canopy',region='SC pine',k=nm[r.taxon_as_published],y=r.above_canopy_mean_calls_night/(r.above_canopy_mean_calls_night+r.below_canopy_mean_calls_night)))
b=pd.read_csv('inputs/db_bavaria_above_canopy.csv'); p=b.pivot_table(index=['k','t'],columns='l',values='c',aggfunc='sum').fillna(0).reset_index(); print(p.to_string())
for r in p.itertuples():
    if r.above_canopy+r.ground>=5: S.append(dict(set='above canopy',region='Bavaria',k=str(r.k).lower().replace(' ','_'),y=r.above_canopy/(r.above_canopy+r.ground)))
e=pd.read_csv('inputs/europe_response.csv'); n=pd.read_csv('inputs/north_america_response.csv')
for r in e[e.axis=='pavd'].itertuples(): S.append(dict(set='broad vegetation',region='Europe 1 km',k=r.species.lower().replace(' ','_'),y=r.estimate))
for r in n.itertuples(): S.append(dict(set='broad vegetation',region='N America 96 km',k=r.species.lower().replace(' ','_'),y=r.slope))
S=pd.DataFrame(S); S['k']=S.k.replace({'cnephaeus_nilssonii':'eptesicus_nilssonii'}); Lv=L.drop_duplicates('species').set_index('species'); al={'pipistrellus_subflavus':'perimyotis_subflavus','lasiurus_cinereus':'aeorestes_cinereus'}; S['voice']=[tr(k,'v') for k in S.k]; S['voice']=S.voice.fillna(pd.Series([tr(al.get(k,k),'v') for k in S.k])); S['bone']=[tr(k,'b') for k in S.k]; S['voice']=S.voice.fillna(S.k.map(Lv.lb)); S['bone']=S.k.map(Lv.lr).fillna(S.bone); S['g']=[gd(k) or gd(al.get(k,k)) for k in S.k]; S.to_csv('results/voice_inputs.csv',index=False); print(S.groupby(['set','region']).agg(n=('k','size'),voice=('voice','count'),bone=('bone','count'),group=('g','count'))); print('no band',S[S.voice.isna()].k.unique()); print(S[S.set=='above canopy'].round(2).to_string())
def test(X,col,within=False,n=9999):
    X=X.dropna(subset=[col]+(['g'] if within else [])); K=sorted(X.k.unique()); ix=pd.Index(K).get_indexer(X.k); v=X.drop_duplicates('k').set_index('k')[col][K].values.astype(float); g=(X.drop_duplicates('k').set_index('k').g.reindex(K)=='aerial').values; reg=X.region.values; y=X.y.values
    def st(V):
        num=0;Wt=0
        for r in np.unique(reg):
            m=reg==r
            if m.sum()<4: continue
            x=rankdata(V[:,ix[m]],axis=1); yy=rankdata(y[m]); c=g[ix[m]] if within else np.zeros(m.sum(),bool); q=np.unique(c)
            for a in q: j=c==a; x[:,j]-=x[:,j].mean(1,keepdims=True); yy[j]-=yy[j].mean()
            s=np.sqrt((x**2).sum(1)*(yy@yy)); w=m.sum()-2-len(q)
            if w<1: continue
            num=num+w*np.arctanh(np.clip(np.where(s>1e-9,(x@yy)/np.maximum(s,1e-9),0),-.97,.97)); Wt+=w
        return num/Wt
    P=[]
    for _ in range(n):
        z=np.arange(len(K))
        if within:
            for a in(0,1): j=np.where(g==a)[0]; z[j]=rng.permutation(j)
        else: z=rng.permutation(len(K))
        P.append(v[z])
    P=np.array(P); o=st(v[None])[0]; nu=st(P); T=cm.cov_of(np.array(K)); B=rng.standard_normal((n,len(K)))@np.linalg.cholesky(T+1e-8*np.eye(len(K))).T; nb=st(B); return dict(rows=len(X),species=len(K),rho=np.tanh(o),p_shuffle=(1+(abs(nu)>=abs(o)-1e-12).sum())/(n+1),p_tree=(1+(abs(nb)>=abs(o)-1e-12).sum())/(n+1))
R=[]; op=S[S.set=='open plots']; ab=S[S.set=='above canopy']; br=S[S.set=='broad vegetation']; sw=op.region=='Aargau'
for nm,X,c,w in(('A1 open plots, without Switzerland',op[~sw],'voice',0),('A1 open plots, without Switzerland',op[~sw],'bone',0),('A2 above the canopy',ab,'voice',0),('A2 Bavaria alone',ab[ab.region=='Bavaria'],'voice',0),('A3 broad vegetation',br,'voice',0),('A3 Europe alone',br[br.region=='Europe 1 km'],'voice',0),('A3 N America alone',br[br.region!='Europe 1 km'],'voice',0),('A1+A2 all new',pd.concat([op[~sw],ab]),'voice',0),('A4 plots and canopy top, aerial hawkers only',pd.concat([op,ab]).query("g=='aerial'"),'voice',0),('A4 plots and canopy top, inside groups',pd.concat([op,ab]),'voice',1)):
    R.append(dict(test=nm,trait=c,**test(X,c,bool(w))))
R=pd.DataFrame(R); R.to_csv('results/voice.csv',index=False); print(R.round(3).to_string())

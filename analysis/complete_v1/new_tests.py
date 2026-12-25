"""python3 new_tests.py : A food height by isotopes, B high flight at masts, C stability of order, D variation between forests. See PLAN.md"""
import os,json; H=os.path.dirname(os.path.abspath(__file__)); os.chdir(H+'/../meta_v1'); exec(open('analyse.py').read().split("B=synth(PH,'bone')")[0]); os.chdir(H); rng=np.random.default_rng(1225); NN=9999; from itertools import combinations
S=pd.read_csv('inputs/surveys.csv'); X=pd.read_csv('inputs/traits.csv').set_index('taxon_key')
for k,f in X.family.dropna().items():
    if k not in cm.fams.index: cm.fams[k]=f
B3=X.bone.where(X.bone_level<=3); B4=X.bone; O=[]
def draws(sp,v,n=NN):
    K=cm.cov_of(np.array(sp)); L=np.linalg.cholesky(K+1e-8*np.eye(len(sp))); return np.array([rng.permutation(v) for _ in range(n)]),rng.standard_normal((n,len(sp)))@L.T
def pooled(groups,trait,name,main=''):
    """groups: list of (label, Series of height by species); one Spearman per group, weights n-3"""
    G=[(l,h[[k for k in h.index if np.isfinite(trait.get(k,np.nan))]]) for l,h in groups]; G=[(l,h) for l,h in G if len(h)>=4]; sp=sorted({k for _,h in G for k in h.index}); v=trait[sp].values.astype(float); ix=pd.Index(sp)
    def st(V):
        z=[];w=[]
        for l,h in G: i=ix.get_indexer(h.index); z.append(np.arctanh(np.clip(C(Rk(V[:,i]))@C(Rk(h.values)[None])[0],-.97,.97))); w.append(max(len(h)-3,1))
        z=np.array(z); w=np.array(w,float); return (z*w[:,None]).sum(0)/w.sum(),z[:,0]
    o,each=st(v[None]); s,b=draws(sp,v); ps,pb=[(1+(np.abs(st(q)[0])>=abs(o[0])-1e-12).sum())/(NN+1) for q in(s,b)]; se=1/np.sqrt(sum(max(len(h)-3,1) for _,h in G)/1.06); r=dict(test=name,main=main,groups=len(G),species=len(sp),rho=np.tanh(o[0]),lo=np.tanh(o[0]-1.96*se),hi=np.tanh(o[0]+1.96*se),each=' '.join(f'{l}:{np.tanh(z):.2f}({len(h)})' for (l,h),z in zip(G,each)),p_shuffle=ps,p_tree=pb,p=max(ps,pb)); O.append(r); return r
# A
I=pd.read_csv('inputs/isotope_heights.csv'); al=dict(artibeus_anderseni='dermanura_anderseni',artibeus_phaeotis='dermanura_phaeotis',artibeus_watsoni='dermanura_watsoni',vampyressa_bidens='vampyriscus_bidens'); I['k']=I.species.replace(al); I['r']=I.groupby(['forest','season']).food_m.rank(pct=True); I['rc']=I.groupby(['forest','season']).capture_m.rank(pct=True); fam=lambda k:X.family.get(k,'Phyllostomidae')
FH=[(f,g.groupby('k').r.mean()) for f,g in I.groupby('forest')]; CAP=S[(S.method=='capture')].copy(); n_=CAP.groupby(['landscape_id','panel_id']).q.transform('size'); CAP=CAP[n_>=4]; CAP['rk']=(CAP.groupby(['landscape_id','panel_id']).q.rank()-1)/(CAP.groupby(['landscape_id','panel_id']).q.transform('size')-1); pos=CAP.groupby(['taxon_key','landscape_id']).rk.mean().groupby('taxon_key').mean()
tr=pd.read_csv('../verify_voice_bone_v1/inputs/neobat_tree_shrub_ledger.csv',dtype=str).drop_duplicates(['sp','ref','plant']); tr=tr[tr.form.isin(['Tree','Shrub'])]; tr['sp']=tr.sp.replace(dict(artibeus_cinereus='dermanura_cinerea',artibeus_glaucus='dermanura_glauca',artibeus_gnomus='dermanura_gnoma',artibeus_anderseni='dermanura_anderseni',artibeus_phaeotis='dermanura_phaeotis',artibeus_watsoni='dermanura_watsoni')); tf=tr.groupby('sp').form.agg(n='size',t=lambda s:(s=='Tree').mean()); tf=tf[tf.n>=5].t
pooled(FH,pos,'A1 food height and position in other forests'); pooled(FH,B3,'A2 food height and bone','main'); pooled(FH,B4,'A2 food height and bone, all finger levels'); pooled(FH,tf,'A3 food height and tree-fruit share','main'); pooled(FH,X.mass,'A4 food height and body mass'); pooled([(f,g.groupby('k').rc.mean()) for f,g in I.groupby('forest')],B3,'A5 capture height at the same two forests and bone')
# bone with mass removed
def resid(a,b):
    d=pd.concat([a,b],axis=1).dropna(); x,y=C(Rk(d.iloc[:,1].values)[None])[0],C(Rk(d.iloc[:,0].values)[None])[0]; return pd.Series(y-(x@y)*x,d.index)
pooled(FH,resid(B3,X.mass),'A2 food height and bone, mass removed'); pooled(FH,resid(tf,X.mass),'A3 tree fruit, mass removed'); pooled(FH,resid(pos,X.mass),'A1 position in other forests, mass removed')
# B
R=pd.DataFrame(json.load(open('inputs/VP8_INPUT.json'))['roemer']); R=R[R.p.notna()].set_index('species'); hp=R.p; q=lambda c,s=1:s*np.log(R[c].astype(float)); lr=np.log(R.D3/R.D5)
for nm,t,m in(('B1 high flight and bone',lr,'main'),('B2 high flight and narrow band',q('BW',-1),'main'),('B3 high flight and low peak frequency',q('PF',-1),''),('B4 wing aspect index',q('ARI'),''),('B5 wing loading index',q('WLI'),''),('B6 body mass',q('mass'),'')):
    pooled([('masts',hp)],t,nm,m)
ve=hp[R.family=='Vespertilionidae']; big=hp[R.nFlights>=100]
for nm,h in(('Vespertilionidae only',ve),('100+ flights',big),('without Nyctalus',hp[~hp.index.str.startswith('nyctalus')])):
    pooled([('masts',h)],lr,f'B1 bone, {nm}'); pooled([('masts',h)],q('BW',-1),f'B2 narrow band, {nm}')
pooled([('masts',hp)],resid(lr,q('mass')),'B1 bone, mass removed'); pooled([('masts',hp)],resid(q('BW',-1),q('mass')),'B2 narrow band, mass removed'); pooled([('masts',hp)],resid(lr,q('BW',-1)),'B1 bone, band removed'); pooled([('masts',hp)],resid(q('BW',-1),lr),'B2 narrow band, bone removed')
# C
def pairs(d):
    t=d.groupby(['taxon_key','landscape_id']).q.mean().unstack(); r=[]
    for a,b in combinations(t.index,2):
        z=np.sign((t.loc[a]-t.loc[b]).dropna().values); z=z[z!=0]
        if len(z)>=2: m=(z>0).sum(); k=len(z); r.append((a,b,k,(m*(m-1)+(k-m)*(k-m-1))/(k*(k-1)),abs((t.loc[a]-t.loc[b]).mean())))
    return pd.DataFrame(r,columns=['a','b','k','same','gap'])
def C_test(bone,name,main='',minf=2):
    P=[]
    for m,d in(('capture',S[S.method=='capture']),('acoustic',S[(S.method=='acoustic')&(S.landscape_id!='Greensboro')])):
        d=d[d.taxon_key.isin(bone.dropna().index)]; p=pairs(d); p['m']=m; P.append(p[p.k>=minf])
    P=pd.concat(P); sp=sorted(set(P.a)|set(P.b)); v=bone[sp].values; ix=pd.Index(sp); ia,ib=ix.get_indexer(P.a),ix.get_indexer(P.b); y=C(Rk(P.same.values)[None])[0]; f=lambda V:C(Rk(np.abs(V[:,ia]-V[:,ib])))@y; o=f(v[None])[0]; s,b=draws(sp,v,4999); P['d']=np.abs(v[ia]-v[ib]); g=pd.qcut(P.d,4,labels=False,duplicates='drop'); ps,pb=[(1+(np.abs(f(q_))>=abs(o)).sum())/5000 for q_ in(s,b)]; O.append(dict(test=name,main=main,groups=len(P),species=len(sp),rho=o,each=' '.join(f'q{i+1}:{x:.2f}' for i,x in P.groupby(g).same.mean().items()),p_shuffle=ps,p_tree=pb,p=max(ps,pb))); return P
P=C_test(B3,'C order more stable when bone differs more','main'); P.to_csv('results/pair_stability.csv',index=False); C_test(B4,'C all finger levels'); C_test(B3,'C pairs seen in 3+ forests',minf=3); C_test(X.voice,'C with voice'); C_test(X.mass,'C with mass')
# D
d=S[(S.method=='capture')&(S.n>=5)&S.n.notna()].copy(); u=d.q*d.n; d['y']=np.log((u+.5)/(d.n-u+.5)); d['v']=1/(u+.5)+1/(d.n-u+.5); d=d.groupby(['landscape_id','taxon_key']).agg(y=('y','mean'),v=('v','mean'),n=('n','sum')).reset_index()
for _ in range(60): d['y0']=d.y; d['y']-=d.groupby('landscape_id').y.transform('mean'); d['mu']=d.groupby('taxon_key').y.transform('mean'); d['y']-=d.mu; 
k=d.groupby('taxon_key').agg(k=('y','size'),var=('y',lambda z:(z**2).sum()/max(len(z)-1,1)),v=('v','mean')); k=k[k.k>=3]; k['ex']=k['var']-k.v
for nm,t,m in(('D variation between forests and wing loading',X.wl,'main'),('D and bone',B3,''),('D and mass',X.mass,''),('D and wing aspect',X.ar,'')): pooled([('species',k.ex)],t,nm,m)
O=pd.DataFrame(O); o=O[O.main=='main'].p.sort_values(); O.loc[o.index,'holm']=np.minimum(1,np.maximum.accumulate(o.values*np.arange(len(o),0,-1))); O.to_csv('results/new_tests.csv',index=False); pd.set_option('display.width',250); print(O.round(3).to_string())

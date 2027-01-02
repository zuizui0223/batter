"""python3 why.py > results/why.txt : see PLAN4.md"""
import os,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); from scipy.stats import rankdata,spearmanr; from scipy import ndimage; T='../../database/tables/'; rng=np.random.default_rng(91); NB=9999; G=lambda k:k.split('_')[0]; pd.set_option('display.width',230)
FAM=pd.read_csv(T+'species.csv.gz',low_memory=False).drop_duplicates('accepted_key').set_index('accepted_key').family; FAM=FAM[FAM.map(lambda x:isinstance(x,str))]
ls=pd.read_csv('../map3d_check/lists.csv.gz'); ss=pd.read_csv('../map3d_check/species.csv.gz').set_index('taxon_id').species; nm=pd.read_csv(T+'species_names.csv.gz').drop_duplicates('name_in_source').set_index('name_in_source').accepted_key; RG={}
for c,q in zip(ls.id,ls.taxa.astype(str)):
    for i in q.replace(';',' ').replace(',',' ').split(): RG.setdefault(nm.get(ss[int(i)],ss[int(i)]),set()).add(c)
RG={k:v for k,v in RG.items() if isinstance(k,str)}
# equal-area grid 360 x 142 (Behrmann)
def xy(c,base): c=c-base; r,k=divmod(c,360); return np.degrees(np.arcsin(np.clip(1-(r+.5)/71,-1,1))),-180+(k+.5)
for base in(0,1):
    a=np.array([xy(c,base) for c in RG['desmodus_rotundus']]); b=np.array([xy(c,base) for c in RG['rhinolophus_hipposideros']]); print('grid check, base %d: Desmodus lat %.0f to %.0f lon %.0f to %.0f; R. hipposideros lat %.0f to %.0f lon %.0f to %.0f; ids %d to %d'%(base,a[:,0].min(),a[:,0].max(),a[:,1].min(),a[:,1].max(),b[:,0].min(),b[:,0].max(),b[:,1].min(),b[:,1].max(),ls.id.min(),ls.id.max()))
import global_land_mask as gl; z=np.load(os.path.join(os.path.dirname(gl.__file__),'globe_combined_mask_compressed.npz')); M=~z['mask']; la,lo=z['lat'],z['lon']; L,n=ndimage.label(M,structure=np.ones((3,3))); 
w=(L[:,0]>0)&(L[:,-1]>0); rep={L[i,-1]:L[i,0] for i in np.where(w)[0]}; 
def cell_land(c):
    la0,lo0=xy(c,BASE); r=(c-BASE)//360; t,b=np.degrees(np.arcsin(np.clip([1-r/71,1-(r+1)/71],-1,1))); i=np.where((la<=t)&(la>=b))[0]; j=np.where((lo>=lo0-.5)&(lo<=lo0+.5))[0]; v=L[i.min():i.max()+1,j.min():j.max()+1]; v=v[v>0]
    if not len(v): return 0
    q,m=np.unique(v,return_counts=True); q=q[m.argmax()]; return rep.get(q,q)
BASE=0; z0=sum(cell_land(c)==0 for c in ls.id); BASE=1; z1=sum(cell_land(c)==0 for c in ls.id); BASE=int(z1<z0); print('cells without land, base 0 / 1:',z0,z1); LAND={c:cell_land(c) for c in ls.id}; print('cells with no land at all %d of %d; landmasses holding bats %d'%(sum(v==0 for v in LAND.values()),len(LAND),len(set(LAND.values()))))
s=pd.read_csv(T+'sister_species.csv.gz').rename(columns=dict(a='a0',b='b0')); s['a']=s.a_accepted; s['b']=s.b_accepted; s=s[s.a.isin(RG)&s.b.isin(RG)&(s.a!=s.b)].reset_index(drop=True)
def rel(a,b):
    A,B=RG[a],RG[b]; o=len(A&B)/min(len(A),len(B)); la_={LAND[c] for c in A}-{0}; lb={LAND[c] for c in B}-{0}; P=np.radians([xy(c,BASE) for c in A]); Q=np.radians([xy(c,BASE) for c in B]); u=lambda p:np.column_stack([np.cos(p[:,0])*np.cos(p[:,1]),np.cos(p[:,0])*np.sin(p[:,1]),np.sin(p[:,0])]); d=6371*np.arccos(np.clip((u(P)@u(Q).T).max(),-1,1)); return o,bool(la_&lb),d
s[['o','land','km']]=[rel(a,b) for a,b in zip(s.a,s.b)]; s['o']=s.o.astype(float); s['km']=s.km.astype(float); s['where']=np.where(s.o>0,'overlap',np.where(s.land.astype(bool),'same land, apart','across sea'))
print('\n## 2 where are sister species now'); print('pairs',len(s),s['where'].value_counts().to_dict()); print('overlap of half or more',(s.o>=.5).sum(),'| apart: median gap km',s[s.o==0].groupby('where').km.median().round(0).to_dict()); print(pd.crosstab(s.family,s['where']).assign(n=lambda x:x.sum(axis=1)).sort_values('n',ascending=False).to_string()); print(s.groupby('where').age_ma.median().round(2).to_dict()); print(pd.crosstab(pd.cut(s.age_ma,[0,1,2,4,30]),s['where']).to_string()); s.to_csv('results/sisters_where.csv',index=False)
# same-source differences
v=pd.read_csv(T+'trait_values.csv.gz',low_memory=False); v=v[(v.estimated!=1)&(v.value>0)&v.accepted_key.notna()&~v.source.str.startswith('batter trait table')|((v.estimated!=1)&(v.value>0)&v.source.str.contains('conenna_traits|conenna_species|measured_species'))]; NAMES=dict(mass_g='body mass',forearm_mm='forearm',peak_frequency_khz='call pitch',aspect_ratio='wing aspect ratio',wing_loading_N_m2='wing loading'); D={}
for t in NAMES:
    q=v[v.trait==t].copy(); q['v']=np.log(q.value.astype(float)); p=q.groupby(['accepted_key','source']).v.median().unstack(); D[t]=p
def dif(a,b,t):
    p=D[t]; 
    if a not in p.index or b not in p.index: return np.nan
    x=(p.loc[a]-p.loc[b]).dropna(); return abs(x.median()) if len(x) else np.nan
for t in NAMES: s[t]=[dif(a,b,t) for a,b in zip(s.a,s.b)]
print('\n## 1 MAIN difference against age (sister pairs, both species from the same source)'); R=[]
for t,nme in NAMES.items():
    q=s.dropna(subset=[t,'age_ma']); y=np.log(np.maximum(q[t].values,.01)); x=np.log(q.age_ma.values); f=lambda x,y:np.cov(x,y)[0,1]/x.var(ddof=1); o=f(x,y); z=np.array([f(rng.permutation(x),y) for _ in range(NB)]); i=rng.integers(0,len(q),(NB,len(q))); B=np.array([f(x[k],y[k]) for k in i]); g=pd.cut(q.age_ma,[0,1,2,4,30]); R.append(dict(trait=nme,pairs=len(q),slope=o,lo=np.percentile(B,2.5),hi=np.percentile(B,97.5),P_zero=(1+(np.abs(z)>=abs(o)).sum())/(NB+1),rho=spearmanr(x,y)[0],**{'%g-%g Ma'%(k.left,k.right):w_ for k,w_ in q.groupby(g,observed=True)[t].median().items()},same_land_n=len(q)))
R=pd.DataFrame(R); k=R.P_zero.rank(method='first'); R['holm']=np.nan; m=0
for i in R.sort_values('P_zero').index: m=max(m,min(1,R.P_zero[i]*(len(R)+1-k[i]))); R.loc[i,'holm']=m
print(R.drop(columns='same_land_n').round(3).to_string(index=False))
c=pd.read_csv('results/axis_pairs.csv.gz'); ref=c[c.level!='same'].copy(); print('for scale, median same-source difference: '+'; '.join('%s same genus %.2f, other genus %.2f'%(nme,np.nanmedian([dif(a,b,t) for a,b in zip(*ref[(ref.axis==nme)&(ref.level=='genus')].sample(min(1500,((ref.axis==nme)&(ref.level=='genus')).sum()),random_state=1)[['a','b']].values.T)]),np.nanmedian([dif(a,b,t) for a,b in zip(*ref[(ref.axis==nme)&(ref.level=='other')].sample(1500,random_state=1)[['a','b']].values.T)])) for t,nme in NAMES.items()))
print('\n## 3 do sisters that overlap differ more? partial rank correlation with overlap, age and family out'); 
for t,nme in NAMES.items():
    q=s.dropna(subset=[t,'age_ma']); X=np.column_stack([np.ones(len(q)),rankdata(q.age_ma)]+[(q.family==f).values.astype(float) for f in q.family.value_counts().index[q.family.value_counts()>=8]]); H=lambda y:y-X@np.linalg.lstsq(X,y,rcond=None)[0]; a,b=H(rankdata(q[t])),H(rankdata(q.o.astype(float))); o=np.corrcoef(a,b)[0,1]; z=np.array([np.corrcoef(a,rng.permutation(b))[0,1] for _ in range(NB)]); print('%-18s n %3d rho %+.2f P %.3f | median difference by place: %s'%(nme,len(q),o,(1+(np.abs(z)>=abs(o)).sum())/(NB+1),q.groupby('where')[t].median().round(3).to_dict()))
print('\n## 4 species-rich genera'); gen={}
for k_ in RG:
    if k_ in FAM.index: gen.setdefault(G(k_),[]).append(k_)
W=[]
for g,sp in gen.items():
    if len(sp)<3: continue
    cells=set().union(*[RG[x] for x in sp]); al=sum(len(RG[x]) for x in sp)/len(cells); r=dict(genus=g,family=FAM[sp[0]],gamma=len(sp),alpha=al,beta=len(sp)/al,area=len(cells))
    for t in('mass_g','forearm_mm'):
        m_=D[t].median(axis=1).reindex(sp).dropna(); r['sd_'+t]=m_.std() if len(m_)>=3 else np.nan
    W.append(r)
W=pd.DataFrame(W); lg=np.log(W[['gamma','alpha','beta','area']]); sh=lambda i:np.cov(lg.beta.values[i],lg.gamma.values[i])[0,1]/lg.gamma.values[i].var(ddof=1); B=[sh(rng.integers(0,len(W),len(W))) for _ in range(NB)]; print('genera with 3+ species %d, %d species; share of the difference in species number that is turnover among places %.0f%% [%.0f, %.0f], more species in one place %.0f%%'%(len(W),W.gamma.sum(),100*sh(np.arange(len(W))),*(100*np.percentile(B,[2.5,97.5])),100-100*sh(np.arange(len(W)))))
for x in('sd_mass_g','sd_forearm_mm','area','alpha'): q=W.dropna(subset=[x]); print('species number against %-14s rho %+.2f P %.4f n %d'%(x,*spearmanr(q.gamma,q[x]),len(q)))
print(W.sort_values('gamma',ascending=False).head(12).round(2).to_string(index=False)); W.to_csv('results/genus_richness.csv',index=False)
print('\n## 5 by family: same genus / other genus'); k_=c[c.level!='same'].copy(); k_['fam']=k_.a.map(FAM); o=[]
for ax in('floor','body mass','forearm','call pitch','wing aspect ratio'):
    for f,h in k_[k_.axis==ax].groupby('fam'):
        a=h[h.level=='genus']; b=h[h.level=='other']; ng=a.a.map(G).nunique()
        if ng>=2 and len(b)>=5: o.append((ax,f,ng,len(a),a.groupby(a.a.map(G)).d.mean().mean()/b.d.mean()))
o=pd.DataFrame(o,columns='axis family genera pairs ratio'.split()); print(o.pivot(index='family',columns='axis',values='ratio').round(2).to_string()); print(o.pivot(index='family',columns='axis',values='genera').to_string()); print(o.groupby('axis').ratio.agg(['size','median',lambda x:(x<1).sum()]).round(2).to_string())
N=pd.read_csv('results/coliving_pairs.csv'); print('\nin one forest, floor gap by family (same genus / other genus, pairs)'); print(N.groupby(['fam','same']).floor.agg(['mean','size']).round(3).unstack().to_string())

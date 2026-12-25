"""python3 open_space.py : A5 of PLAN.md"""
src=open('voice.py').read(); exec(src.split("R=[]; op=S")[0].replace("print(p.to_string())","").replace("print(S[S.set=='above canopy']","(S[S.set=='above canopy']"))
t1=pd.read_csv('inputs/traits.csv').set_index('species'); t2=pd.read_csv('inputs/greensboro_traits.csv').set_index('species'); rc=pd.read_csv('inputs/regional_calls.csv').set_index('species'); al={'saccolaimus_flaviventris':'saccolaimus_flaviventris'}
def vv(k):
    x=tr(k,'v')
    if np.isfinite(x): return x
    for q in(t1,t2):
        if k in q.index and q.Band[k]>0: return -np.log(q.Band[k])
    if k in rc.index: return -np.log(rc.high_khz[k]-rc.low_khz[k])
    return np.nan
E=[]
m=pd.read_csv('inputs/mangrove.csv'); m=m[m.foraging_eligible==1]; c=['over4m','above_to4m','beside_open','beside_surface','inside']; m['n']=m[c].sum(axis=1); m=m[m.species.notna()].groupby('species')[c+['n']].sum().reset_index()
for r in m[m.n>=5].itertuples(): E.append(dict(region='Kimberley',k=r.species,n=r.n,y=(r.over4m+r.above_to4m)/r.n))
g=pd.read_csv('inputs/greensboro_seasons.csv'); sp=[x for x in g.columns if '_' in x and x not in('total_raw','id_raw')]; a=g.groupby('site')[sp].sum()
for s in sp: E.append(dict(region='Greensboro',k=s,n=a.loc['roof',s]+a.loc['woods',s],y=a.loc['roof',s]/(a.loc['roof',s]+a.loc['woods',s])))
f=pd.read_csv('inputs/pafuri.csv')
for r in f[f.species.notna()&(f.observations>=5)].itertuples(): E.append(dict(region='Pafuri',k=r.species,n=r.observations,y=r.open_pct/100))
for r in S[(S.set=='above canopy')&(S.region=='Bavaria')].itertuples(): E.append(dict(region='Bavaria',k=r.k,n=np.nan,y=r.y))
E=pd.DataFrame(E); E['voice']=[vv(k) for k in E.k]; hd=[k.split('_')[0] in('rhinolophus','hipposideros','macronycteris','rhinonicteris','doryrhina','triaenops') for k in E.k]; E['high_duty']=hd; ex={'saccolaimus':'aerial','chaerephon':'aerial','mops':'aerial','tadarida':'aerial','taphozous':'aerial','nyctophilus':'animal_glean','chalinolobus':'aerial','pipistrellus':'aerial','vespadelus':'aerial','scotorepens':'aerial','mormopterus':'aerial','ozimops':'aerial','miniopterus':'aerial','nycticeius':'aerial','lasionycteris':'aerial','lasiurus':'aerial','eptesicus':'aerial','perimyotis':'aerial','scotophilus':'aerial','nycteris':'animal_glean','myotis':'trawl','macroderma':'animal_glean'}; E['g']=[gd(k) or ex.get(k.split('_')[0]) for k in E.k]; E.to_csv('results/open_space_inputs.csv',index=False); print(E.assign(band=np.exp(-E.voice)).round(2).to_string())
def one(X): 
    T0=globals()['test']; return T0
test_src=src.split("def test(")[1].split("\nR=[]")[0]; exec("def test("+test_src)
X=E[~E.high_duty].dropna(subset=['voice']); cnt=X.groupby('region').size(); X=X[X.region.map(cnt)>=4]; R=[]
def add(n,Z,w=False):
    try: R.append(dict(test=n,regions=Z.region.nunique(),**test(Z.assign(set='x'),'voice',w)))
    except ZeroDivisionError: R.append(dict(test=n,regions=Z.region.nunique()))
add('A5 all four landscapes',X)
for r in X.region.unique(): add('  only '+r,X[X.region==r])
for r in X.region.unique(): add('  without '+r,X[X.region!=r])
add('A5 aerial hawkers only',X[X.g=='aerial']); add('A5 inside foraging groups',X,True)
sc=S[(S.region=='SC pine')].assign(voice=lambda d:[vv(k) for k in d.k])[['region','k','y','voice','g']]; print(sc.assign(band=np.exp(-sc.voice)).round(2)); add('A5 plus South Carolina',pd.concat([X,sc.dropna(subset=['voice'])]))
O=S[(S.set=='open plots')&S.voice.notna()][['region','k','y','voice','g']]; allp=pd.concat([X,O[O.region!='Aargau']]); add('A1+A5 all without Switzerland',allp); add('A1+A5 aerial hawkers only',allp[allp.g=='aerial']); add('A1+A5 inside foraging groups',allp,True)
R=pd.DataFrame(R); R.to_csv('results/open_space.csv',index=False); print(R.round(4).to_string())

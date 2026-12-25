"""Written after seeing results/main.json. Descriptive: what drives H3 in Apennines, all regions together, Borneo totals."""
import io,contextlib,json
src=open('run.py').read().split('a,b=h3A(),h3B()')[0]; exec(src); O={}
d0=AB.copy(); full=h3A(1999); O['H3 Apennines']=full
def without(sp=None,pl=None):
    global AB,AP; k,p=AB,AP
    if sp: AB=AB[AB.k!=sp]
    if pl: AB=AB[AB['plot']!=pl]; AP=AP.drop(pl)
    r=h3A(1999); AB,AP=k,p; return r
big=[s for s in YA.index if YA.loc[s].sum()>=5 and np.isfinite(trA.lb.get(s,np.nan))]
O['without species']={s:{k:v for k,v in without(sp=s).items() if k in('gamma','p_less')} for s in big}
g=[(p,without(pl=p)['gamma']) for p in AP.index]; O['without plot, gamma range']=[min(g,key=lambda q:q[1]),max(g,key=lambda q:q[1])]
# height sorting itself in Apennines, open half against closed half of plots
md=AP['open'].median(); 
for nm,q in(('closed half',AP.index[AP['open']<=md]),('open half',AP.index[AP['open']>md])):
    e=AB[AB['plot'].isin(q)&AB.k.isin(big)].groupby('k')[['ground','canopy']].sum(); e=e[e.sum(1)>=5]; O[nm]=dict(species=len(e),rho=rho(trA.lb[e.index].values,(e.canopy/e.sum(1)).values),upper_share=(e.canopy/e.sum(1)).round(2).to_dict())
# all regions with measured or mapped openness
V1=pd.read_csv(H.parent/'canopy_gap_v1/results/A_species.csv'); Rg={'Aargau':V1[V1.forest=='Aargau'].set_index('taxon_key').G,'Belarus':V1[V1.forest=='Belarus'].set_index('taxon_key').G,'Apennines':pd.Series(g1['O'],g1['k']),'Kilimanjaro':pd.Series(g2['O'],[ky[k] for k in g2['k']])}
tv={k:(SP.lb if k in('Aargau','Belarus') else trA.lb if k=='Apennines' else pd.Series(trK.pf.values,ky.values)) for k in Rg}
def joint(names,n=9999):
    S=sorted(set().union(*[set(Rg[k].index) for k in names if k!='Kilimanjaro'])); eu=pd.Series({s:next(tv[k][s] for k in names if k!='Kilimanjaro' and s in Rg[k].index) for s in S}); ka='Kilimanjaro' in names; kv=tv['Kilimanjaro'].reindex(Rg['Kilimanjaro'].index)
    f=lambda e,a:np.array([rho((a if k=='Kilimanjaro' else e).reindex(Rg[k].index).values,Rg[k].values) for k in names]); ob=f(eu,kv); nu=np.array([f(pd.Series(rng.permutation(eu.values),eu.index),pd.Series(rng.permutation(kv.values),kv.index)).mean() for _ in range(n)]); return dict(regions=dict(zip(names,ob.round(2))),mean=ob.mean(),p_shuffle=(1+(nu>=ob.mean()-1e-12).sum())/(n+1))
O['four regions']=joint(['Aargau','Belarus','Apennines','Kilimanjaro'],1999); O['inside forest, three']=joint(['Aargau','Belarus','Apennines'],1999)
# Borneo, published Table 1; call groups with a stated detection range
n={'old':23,'heavy':73}; T={'FM':(1,628,2556),'S1':(2,10,271),'S2':(2,241,980),'S3':(3,2373,2053),'S4':(2,770,499),'S5':(2,3911,6180),'S6':(3,9249,7019)}; b=pd.DataFrame(T,index=['range','old','heavy']).T; b['heavy_over_old']=(b.heavy/n['heavy'])/(b.old/n['old']); O['Borneo']=dict(rho_range_vs_heavily_logged=rho(b.range.values,b.heavy_over_old.values),ratio=b.heavy_over_old.round(2).to_dict())
print(json.dumps(O,indent=1,default=float)); json.dump(O,open('results/posthoc.json','w'),indent=1,default=float)

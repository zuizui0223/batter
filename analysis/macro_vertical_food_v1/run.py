"""python3 run.py : see PLAN.md"""
import os; HM=os.path.dirname(os.path.abspath(__file__)); HH=os.path.join(HM,'../trait_three_niches_v1'); src=open(os.path.join(HH,'data.py')).read().replace('os.path.dirname(os.path.abspath(__file__))','HH'); exec(src); RS=os.path.join(HM,'results/'); from scipy.stats import rankdata
g_=pd.read_csv(os.path.join(HM,'inputs/food_plant_height.csv')).set_index('bat_key'); D['stature']=g_.plant_height.reindex(D.index); D['units']=g_.plant_units.reindex(D.index); D['fr']=t.diet_fruit_pct.reindex(D.index); D['lon']=pd.Series({k:c.loc[v,'lon'].mean() for k,v in R.items() if isinstance(k,str) and v}); D['realm']=np.where(D.lon<-30,'Americas',np.where(D.lon<60,'Africa','Asia-Pacific')); c['realm']=np.where(c.lon<-30,'Americas',np.where(c.lon<60,'Africa','Asia-Pacific')); cid=c.index.values; pos=pd.Series(np.arange(len(cid)),index=cid); NB=4999
def inc(keys): Z=np.zeros((len(cid),len(keys)),bool); [Z.__setitem__((pos[R[k]].values,j),True) for j,k in enumerate(keys)]; return Z
def draws(keys,v,grp,n=NB,seed=1):
    g=np.random.default_rng(seed); G=pd.factorize(np.asarray(grp,dtype=object))[0]; a=np.empty((n,len(v)))
    for u in range(G.max()+1): j=np.where(G==u)[0]; a[:,j]=v[j][np.argsort(g.random((n,len(j))),1)]
    Lc=np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in keys]))+1e-6*np.eye(len(v))); b=g.standard_normal((n,len(v)))@Lc.T; o=np.sort(v)[np.argsort(np.argsort(b,1),1)]
    return a,o
P_=lambda o,z:(1+(np.abs(z-np.nanmean(z))>=abs(o-np.nanmean(z))-1e-12).sum())/(np.isfinite(z).sum()+1)
def rk(a,b): a=rankdata(a,axis=0); b=rankdata(b); a=a-a.mean(0); b=b-b.mean(); return (a*b[:,None]).sum(0)/np.sqrt((a**2).sum(0)*(b**2).sum())
def sdmean(Zc,F):
    n=Zc.sum(1)[:,None]; m=(Zc@F.T)/n; s2=(Zc@(F.T**2))/n-m**2; return np.sqrt(np.maximum(s2,0)*n/(n-1)),m
def nn(Zc,F):
    o=np.empty((len(Zc),len(F)))
    for i,z in enumerate(Zc.astype(bool)): x=np.sort(F[:,z],1); d=np.diff(x,axis=1); o[i]=np.minimum(np.c_[d,d[:,-1:]],np.c_[d[:,:1],d]).mean(1)
    return o
OUT=[]
def cells(nm,var,realm,pool,known,mincov=.5,seed=1,near=False):
    kp=[k for k in D.index[pool&(D.realm==realm)]]; kn=[k for k in D.index[known&pool&(D.realm==realm)]]; Zp,Zk=inc(kp),inc(kn); np_,nk=Zp.sum(1),Zk.sum(1); u=(c.realm.values==realm)&(nk>=4)&(nk>=mincov*np_)&c[CL].notna().all(axis=1).values
    if u.sum()<50: print(nm,'too few cells',u.sum()); return
    Zc=Zk[u].astype(float); v=D.loc[kn,var].values.astype(float); a,b=draws(kn,v,['x']*len(kn),seed=seed); rich=np.log(np_[u]); X=dict(richness=rich,cold=c.cold.values[u],rain=c.rain.values[u],season=c.season.values[u],latitude=np.abs(c.lat.values[u])); res={}
    for q,F in(('obs',v[None]),('shuffle',a),('tree',b)):
        S_=[];Mn=[]
        for i in range(0,len(F),500): s1,m1=sdmean(Zc,F[i:i+500]); S_.append({k:rk(s1,x) for k,x in X.items()}|{'level':s1.mean(0)}); Mn.append({k:rk(m1,x) for k,x in X.items()})
        res[q]=({k:np.concatenate([s_[k] for s_ in S_]) for k in S_[0]},{k:np.concatenate([s_[k] for s_ in Mn]) for k in Mn[0]})
    for w,lab in((0,'spread'),(1,'mean')):
        for k in res['obs'][w]: o=res['obs'][w][k][0]; OUT.append(dict(sample=nm,realm=realm,trait=var,measure=lab,against=k,species=len(kn),cells=int(u.sum()),value=o,null_mean=res['shuffle'][w][k].mean(),P_shuffle=P_(o,res['shuffle'][w][k]),P_tree=P_(o,res['tree'][w][k])))
    if near:
        o=nn(Zc,v[None])[:,0]; za,zb=nn(Zc,a[:999]),nn(Zc,b[:999]); OUT.append(dict(sample=nm,realm=realm,trait=var,measure='nearest gap',against='level',species=len(kn),cells=int(u.sum()),value=o.mean(),null_mean=za.mean(),P_shuffle=P_(o.mean(),za.mean(0)),P_tree=P_(o.mean(),zb.mean(0)))); OUT.append(dict(sample=nm,realm=realm,trait=var,measure='nearest gap',against='richness',species=len(kn),cells=int(u.sum()),value=rk(o[:,None],rich)[0],null_mean=rk(za,rich).mean(),P_shuffle=P_(rk(o[:,None],rich)[0],rk(za,rich)),P_tree=P_(rk(o[:,None],rich)[0],rk(zb,rich))))
    # pairs
    M_=Zk.astype(float); sz=M_.sum(0); W=(M_.T@M_)/np.minimum.outer(sz,sz); i,j=np.triu_indices(len(kn),1); ov=W[i,j]; dd=lambda F:np.abs(F[:,i]-F[:,j]).T; f=lambda F:np.concatenate([rk(dd(F[x:x+500]),ov) for x in range(0,len(F),500)]); o=f(v[None])[0]; OUT.append(dict(sample=nm,realm=realm,trait=var,measure='pair difference',against='range overlap',species=len(kn),cells=int(u.sum()),value=o,null_mean=f(a).mean(),P_shuffle=P_(o,f(a)),P_tree=P_(o,f(b))))
    if nm=='main':
        s1,m1=sdmean(Zc,v[None]); e=c.loc[cid[u],['lon','lat','row','col']].assign(realm=realm,rich=np_[u],known=nk[u],spread=s1[:,0],mean=np.exp(m1[:,0])); return e
fr=D.fr>=50; st=D.stature.notna(); fi_=D.finger.notna(); al=D.fr.notna(); mp=[]
for r_ in('Americas','Asia-Pacific'): mp.append(cells('main','stature',r_,fr,st,near=True))
pd.concat([m for m in mp if m is not None]).round(4).to_csv(RS+'cells.csv.gz')
cells('3+ units','stature','Americas',fr,st&(D.units>=3)); cells('coverage 70%','stature','Americas',fr,st,.7)
cells('fingers, fruit-eaters','finger','Americas',fr,fi_); cells('fingers, all diets','finger','Americas',al,fi_&~D.hd); cells('fingers, all diets','finger','Africa',al,fi_&~D.hd,.3)
# continents
d=D[fr&st]; k=list(d.index); v=d.stature.values; am=(d.realm=='Americas').values; a,b=draws(k,v,['x']*len(k)); f1=lambda F:F[:,am].mean(1)-F[:,~am].mean(1); f2=lambda F:np.log(F[:,am].std(1,ddof=1)/F[:,~am].std(1,ddof=1)); f3=lambda F:(F[:,am]<np.log(10)).mean(1)-(F[:,~am]<np.log(10)).mean(1)
for nm,f in(('mean difference (log)',f1),('log ratio of spread',f2),('share under 10 m, difference',f3)): o=f(v[None])[0]; OUT.append(dict(sample='continents',realm='Americas - others',trait='stature',measure=nm,against='',species=len(k),cells=0,value=o,null_mean=f(a).mean(),P_shuffle=P_(o,f(a)),P_tree=P_(o,f(b))))
O=pd.DataFrame(OUT); O['P']=O[['P_shuffle','P_tree']].max(axis=1); O.to_csv(RS+'tests.csv',index=False); pd.set_option('display.width',250,'display.max_rows',300); print(O.round(4).to_string())
print(d.groupby('realm').stature.agg(['size','mean','std']).assign(m=lambda x:np.exp(x['mean'])).round(2).to_string()); print(d.groupby('realm').stature.quantile([.1,.5,.9]).map(np.exp).round(1).unstack().to_string())
p=[O[(O['sample']=='main')&(O.realm=='Americas')&(O.measure=='spread')&(O.against=='richness')].P.iloc[0],O[(O['sample']=='main')&(O.realm=='Americas')&(O.measure=='pair difference')].P.iloc[0],O[O.measure=='mean difference (log)'].P.iloc[0]]; p=np.array(p); i=p.argsort(); h=np.zeros(3); m=0
for x,y in enumerate(i): m=max(m,min(1,p[y]*(3-x))); h[y]=m
print('MAIN Holm: spread with richness %.4f, pairs %.4f, continents %.4f'%tuple(h)); D[st|fi_][['family','realm','stature','units','finger','fr','cells']].round(4).to_csv(RS+'species.csv')

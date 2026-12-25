"""python3 fruit.py : B4 of PLAN.md"""
src=open('bone.py').read().split("one=np.ones(len(K)); dg=")[0]; exec(src)
f0=pd.read_csv('inputs/neobat_tree_shrub_ledger.csv',dtype=str); print(f0.form.value_counts().to_dict()); a=f0.drop_duplicates(['sp','ref','plant']); a=a[a.form.isin(['Tree','Shrub'])]; al2={'artibeus_cinereus':'dermanura_cinerea','artibeus_glaucus':'dermanura_glauca','artibeus_gnomus':'dermanura_gnoma','artibeus_anderseni':'dermanura_anderseni'}; a=a.assign(sp=a.sp.replace(al2)); TF=a.groupby('sp').form.agg(n='size',tree=lambda s:(s=='Tree').mean())
# all fruit-eaters with a position, bone not required
Y=PH[(PH.guild=='fruit')].copy(); n_=PH.groupby(['landscape_id','panel_id']).q.transform('size'); A2=PH[n_>=4].copy(); A2['r']=(A2.groupby(['landscape_id','panel_id']).q.rank()-1)/(A2.groupby(['landscape_id','panel_id']).q.transform('size')-1); fx=A2[A2.guild=='fruit'].groupby(['taxon_key','landscape_id']).r.mean().reset_index(); uu=fx.groupby('taxon_key').r.agg(['mean','size']); uu=uu.join(TF,how='left'); uu['bone']=[X.drop_duplicates('taxon_key').set_index('taxon_key').bone.get(k,np.nan) for k in uu.index]; print(uu.sort_values('tree').round(2).to_string())
def fit(d,cols):
    global K,C0,y,m
    K=np.array(d.index); C0=cm.cov_of(K); C0=C0/np.diag(C0).mean(); y=d['mean'].values; m=d['size'].values.astype(float); r=gls(np.c_[np.ones(len(K)),*[z(d[c].values) for c in cols]]); return {c:(round(r[3][i+1],3),round(2*Tt.sf(abs(r[3][i+1]/np.sqrt(r[4][i+1,i+1])),r[5]),4)) for i,c in enumerate(cols)},len(K),r[1]
E=uu[uu.n>=5]; R=[]
for nm,d,c in(('tree fruit',E,['tree']),('tree fruit + bone',E.dropna(subset=['bone']),['tree','bone']),('tree fruit, 10+ records',uu[uu.n>=10],['tree']),('without Carollia, Rhinophylla',E[~E.index.str.startswith(('carollia','rhinophylla'))],['tree']),('species in 2+ forests',E[E['size']>=2],['tree'])):
    r=fit(d,c); print(nm,r); R.append(dict(test=nm,species=r[1],lam=r[2],**{f'{k}_{q}':v[i] for k,v in r[0].items() for i,q in enumerate(('b','p'))}))
pd.DataFrame(R).to_csv('results/fruit.csv',index=False); print('rank rho',np.corrcoef(rankdata(E.tree),rankdata(E['mean']))[0,1].round(2))

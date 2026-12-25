"""python3 open.py : inside a landscape, do insect-eaters that hunt in the air use the open side more than gleaners and trawlers? Species labels shuffled over species, shared by all regions. Then the same for call bandwidth inside groups. Third: what carries the fruit against gleaner contrast."""
import numpy as np,pandas as pd; from scipy.stats import rankdata; rng=np.random.default_rng(5)
L=pd.read_csv('results/openness_by_group.csv'); k={'tadarida_aegyptiaca':'aerial','chaerephon_pumilus':'aerial','neoromicia_nana':'aerial','scotophilus_dinganii':'aerial','miniopterus_natalensis':'aerial','nycteris_thebaica':'animal_glean'}; L['g']=L.g.fillna(L.species.map(k)); L['a']=(L.g=='aerial').astype(float)
for nm,X in(('three European landscapes',L[L.region.isin(['Aargau','Belarus','Italy'])]),('with Kilimanjaro (all habitats)',L[L.region!='Kili_forest'])):
    X=X.copy(); X['r']=X.groupby('region').response.transform(lambda s:(s.rank()-1)/(len(s)-1)); S=sorted(X.species.unique()); a=X.drop_duplicates('species').set_index('species').a[S].values; ix=pd.Index(S).get_indexer(X.species); reg=X.region.values
    def st(a):
        d=[];w=[]
        for r in np.unique(reg):
            m=reg==r; u=a[ix[m]]; y=X.r.values[m]
            if 0<u.sum()<len(u): d.append(y[u==1].mean()-y[u==0].mean()); w.append(1/(1/u.sum()+1/(1-u).sum()))
        return np.dot(d,w)/sum(w),d
    o,d=st(a); nu=np.array([st(rng.permutation(a))[0] for _ in range(9999)]); print(nm,'species',len(S),'aerial',int(a.sum()),'difference in rank',round(o,3),'by region',np.round(d,2),'P',(1+(abs(nu)>=abs(o)-1e-12).sum())/10000)
    # bandwidth inside groups
    v=X.drop_duplicates('species').set_index('species').lb[S].values; g=a
    def sv(v,within):
        n=0;W=0
        for r in np.unique(reg):
            m=reg==r; x=rankdata(v[ix[m]]); y=rankdata(X.r.values[m]); c=g[ix[m]] if within else np.zeros(m.sum())
            for q in np.unique(c): x[c==q]-=x[c==q].mean(); y[c==q]-=y[c==q].mean()
            z=(x@y)/np.sqrt((x@x)*(y@y)) if (x@x)*(y@y)>0 else 0; w=max(m.sum()-2-len(np.unique(c))+1,1); n+=w*np.arctanh(np.clip(z,-.97,.97)); W+=w
        return np.tanh(n/W)
    for within in(0,1):
        ob=sv(v,within); nu=[]
        for _ in range(4999):
            p=np.arange(len(S)); 
            if within: 
                for q in(0,1): i=np.where(g==q)[0]; p[i]=rng.permutation(i)
            else: p=rng.permutation(len(S))
            nu.append(sv(v[p],within))
        print('   narrow call and open side','inside groups' if within else 'all',round(ob,2),'P',(1+(abs(np.array(nu))>=abs(ob)-1e-12).sum())/5000)
print(L[L.region.isin(['Aargau','Belarus','Italy'])].sort_values(['region','response'])[['region','species','g','response']].round(2).to_string())

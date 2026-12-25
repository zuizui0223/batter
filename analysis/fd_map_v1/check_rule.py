"""python3 check_rule.py : is the layer difference of a forest predicted by positions measured in other forests, beyond shuffled positions? Also the food trait alone, and map without rarely caught species."""
import re; src=open('fd.py').read(); exec(src.split("O=[];keepR=None")[0]); exec("def layers(M,U,d): nz=lambda p:p/p.sum(1,keepdims=True); a,b,t=nz(M*U),nz(M*(1-U)),nz(M); return np.einsum('ci,cj,ij->c',a,a,d),np.einsum('ci,cj,ij->c',b,b,d),np.einsum('ci,cj,ij->c',t,t,d)")
for dims in(('size','wing','food'),('food',)):
    F=[]
    for f,h in P0.groupby('landscape_id'):
        o=P0[P0.landscape_id!=f].groupby('taxon_key').q.mean(); h=h[h.taxon_key.isin(o.index)&h.taxon_key.map(lambda s:pd.notna(A.guild.get(s)))]
        if len(h)<5 or np.ptp(h.q)==0: continue
        D0=dist(list(h.taxon_key),dims); D0=np.where(np.isfinite(D0),D0,np.nanmean(D0)); F.append((f,list(h.taxon_key),h.q.values,D0,o))
    ob=lambda q,D0:(lambda a,b,_:(b-a)[0])(*layers(np.ones((1,len(q))),q,D0)); y=np.array([ob(q,D0) for _,_,q,D0,_ in F]); c=lambda a,b:np.corrcoef(rankdata(a),rankdata(b))[0,1]
    x=np.array([ob(o[k].values,D0) for _,k,_,D0,o in F]); S=sorted(P0.taxon_key.unique()); K=cm.cov_of(np.array(S)); L=np.linalg.cholesky(K+1e-8*np.eye(len(S))); allu=np.sort(P0.groupby('taxon_key').q.mean().values); ns=[];nb=[]
    for _ in range(1999):
        for tree,B in((0,ns),(1,nb)):
            u=pd.Series(allu[np.argsort(np.argsort(L@rng.standard_normal(len(S))))] if tree else rng.permutation(allu),S); B.append(c(np.array([ob(u[k].values,D0) for _,k,_,D0,_ in F]),y))
    p=lambda B:(1+(np.abs(B)>=abs(c(x,y))).sum())/2000; print(dims,'forests',len(F),'same sign',int((x*y>0).sum()),'rho',round(c(x,y),3),'P shuffle',p(np.array(ns)),'P tree',p(np.array(nb)))
C=pd.read_csv('../community_map_pilot/neotropical_cells.csv.gz',usecols=['lat','lon','roster']); print(sorted(C.lat.unique())[:4],np.diff(sorted(C.lat.unique()))[:5],np.diff(sorted(C.lon.unique()))[:5])
g=P0.groupby('taxon_key').agg(k=('landscape_id','nunique'),u=('q','mean')); 
for mink in(1,2,3):
    ph=sorted({s for r in C.roster for s in r.split(';') if A.family.get(s)=='Phyllostomidae' and g.k.get(s,0)>=mink}); 
    for dims in(('size','wing','food'),('food',),('size','wing')):
        d=dist(ph,dims); d=np.where(np.isfinite(d),d,np.nanmean(d)); M=np.array([[s in set(r.split(';')) for s in ph] for r in C.roster]).astype(float); a,b,t=layers(M,g.u[ph].values,d); print('min forests',mink,'species',len(ph),dims,'upper',a.mean().round(3),'lower',b.mean().round(3),'cells lower>upper',(b>a).mean().round(3))

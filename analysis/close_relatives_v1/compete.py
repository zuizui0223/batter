"""python3 compete.py > results/compete.txt : do two species of one genus push each other out, site by site? See PLAN5.md"""
import os,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); T='../../database/tables/'; rng=np.random.default_rng(101); NB=9999; G=lambda k:k.split('_')[0]; pd.set_option('display.width',220); pd.set_option('display.max_rows',200)
FAM=pd.read_csv(T+'species.csv.gz',low_memory=False).drop_duplicates('accepted_key').set_index('accepted_key').family; mass=np.log(pd.read_csv(T+'traits.csv.gz').set_index('accepted_key').mass_g)
c=pd.read_csv(T+'community.csv.gz',low_memory=False); c=c[c.accepted_key.notna()&c.site.notna()]; c['value']=pd.to_numeric(c.value,errors='coerce').fillna(0); c=c[~c.dataset.str.contains('published totals|668')]; c.loc[c.dataset.eq('Cevennes mixed and pure stands')&c.method.astype(str).str.contains('50'),'value']=np.nan; c=c.dropna(subset=['value'])
def curve(M,n,rng):
    S=[set(np.where(r)[0]) for r in M.astype(bool)]; k=len(S); out=[]; burn=max(2000,20*k); per=max(200,2*k)
    def step(t):
        for _ in range(t):
            i,j=rng.choice(k,2,replace=False); a,b=S[i]-S[j],S[j]-S[i]; l=len(a)
            if a and b: u=rng.permutation(list(a|b)); co=S[i]&S[j]; S[i]=co|set(u[:l].tolist()); S[j]=co|set(u[l:].tolist())
    step(burn)
    for _ in range(n):
        step(per); Z=np.zeros(M.shape,np.float32)
        for i,s in enumerate(S): Z[i,list(s)]=1
        out.append(Z.T@Z)
    return np.array(out)
R=[]
for ds,q in c.groupby('dataset'):
    M=q.pivot_table(index='site',columns='accepted_key',values='value',aggfunc='sum',fill_value=0); M=M[M.sum(axis=1)>0]
    if len(M)<10: continue
    tot=M.sum(axis=1).values.astype(float); occ=(M>0).sum(); k=occ.index[(occ>=5)&(occ>=.2*len(M))]; k=[x for x in k if isinstance(FAM.get(x),str)]; X=M[k].values.astype(float); binary=set(np.unique(X))<={0.,1.}; B=(M>0).values; ci=[list(M.columns).index(x) for x in k]
    if len(k)<3: continue
    N=curve(B,999 if len(M)<400 else 199,rng); O=B.astype(float).T@B.astype(float); mu,sd=N.mean(0),N.std(0)
    for i in range(len(k)):
        for j in range(i+1,len(k)):
            if FAM[k[i]]!=FAM[k[j]]: continue
            r=np.nan
            if not binary:
                E=np.column_stack([np.ones(len(M)),np.log1p(np.maximum(tot-X[:,i]-X[:,j],0))]); a,b=np.log1p(X[:,i]),np.log1p(X[:,j]); a=a-E@np.linalg.lstsq(E,a,rcond=None)[0]; b=b-E@np.linalg.lstsq(E,b,rcond=None)[0]; r=np.corrcoef(a,b)[0,1]
            s=sd[ci[i],ci[j]]; R.append(dict(data=ds,sites=len(M),a=k[i],b=k[j],fam=FAM[k[i]],same=G(k[i])==G(k[j]),r=r,z=(O[ci[i],ci[j]]-mu[ci[i],ci[j]])/s if s>0 else np.nan))
R=pd.DataFrame(R); R['dm']=[abs(mass.get(a,np.nan)-mass.get(b,np.nan)) for a,b in zip(R.a,R.b)]; R.to_csv('results/compete_pairs.csv',index=False)
def test(D,v):
    D=D.dropna(subset=[v]); L=[]
    for (ds,f),q in D.groupby(['data','fam']):
        if q.same.sum()==0 or (~q.same).sum()==0: continue
        sp=sorted(set(q.a)|set(q.b)); ix={s:i for i,s in enumerate(sp)}; L.append((q.a.map(ix).values,q.b.map(ix).values,np.array([G(s) for s in sp]),q[v].values,ds,f))
    def st(perm):
        d=[];w=[]
        for a,b,g,y,_,_ in L: g=rng.permutation(g) if perm else g; m=g[a]==g[b]; d.append(y[m].mean()-y[~m].mean()); w.append(m.sum())
        return np.average(d,weights=w)
    o=st(False); z=np.array([st(True) for _ in range(NB)]); return o,(1+(np.abs(z-z.mean())>=abs(o-z.mean())-1e-12).sum())/(NB+1),L
print('surveys %d, sites %d, species %d; same-genus pairs %d (%d distinct), other-genus %d'%(R.data.nunique(),R.drop_duplicates('data').sites.sum(),len(set(R.a)|set(R.b)),R.same.sum(),R[R.same].drop_duplicates(['a','b']).shape[0],(~R.same).sum())); print(R.groupby(['data','fam','same'])[['r','z']].mean().round(2).join(R.groupby(['data','fam','same']).size().rename('pairs')).join(R.groupby(['data','fam','same']).sites.first()).to_string())
P=[]
for v,n in(('r','numbers, site by site'),('z','presence together')):
    o,p,L=test(R,v); s=R[R.same][v].dropna(); P.append(p); B=s.values[rng.integers(0,len(s),(NB,len(s)))].mean(1); print('\n%s: same genus mean %+.3f [%+.3f, %+.3f] (n %d, positive in %d), other genus %+.3f; difference inside survey and family %+.3f, P %.4f'%(n,s.mean(),*np.percentile(B,[2.5,97.5]),len(s),(s>0).sum(),R[~R.same][v].mean(),o,p))
p=sorted(P); print('Holm: numbers %.4f, presence %.4f'%tuple(min(1,max(2*p[0],p[1])) if x==p[1] else min(1,2*p[0]) for x in P))
for lab,D in(('captures only',R[~R.data.str.contains('acoustic|England|Limousin|Cevennes|Kilim|SAFE|Cansiglio')]),('sound only',R[R.data.str.contains('acoustic|England|Limousin|Cevennes|Kilim|SAFE|Cansiglio')]),('leaf-nosed only',R[R.fam=='Phyllostomidae'])): print(lab,' '.join('%s %+.3f P %.3f (same %+.3f);'%(v,*test(D,v)[:2],D[D.same][v].mean()) for v in('r','z')))
q=R[R.same].dropna(subset=['dm','r']); q=q.groupby(['a','b']).agg(r=('r','mean'),z=('z','mean'),dm=('dm','first'),surveys=('data','nunique')).reset_index(); from scipy.stats import spearmanr; print('\nsame genus, size difference against r: rho %.2f P %.3f; against z: rho %.2f P %.3f (n %d)'%(*spearmanr(q.dm,q.r),*spearmanr(q.dm,q.z),len(q))); print(q.sort_values('surveys',ascending=False).round(2).head(40).to_string(index=False))

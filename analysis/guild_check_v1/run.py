"""python3 run.py : does finger ratio still go with vertical position inside feeding groups? Prompted by joint_open/JOINT.md (eefe1378), run on the 23 forests of ../meta_v1."""
import os; H=os.path.dirname(os.path.abspath(__file__)); os.chdir(H+'/../meta_v1'); exec(open('analyse.py').read().split("B=synth(PH,'bone')")[0]); os.chdir(H); rng=np.random.default_rng(54)
G=PH.dropna(subset=['bone']); G=G[G.guild.notna()&(G.guild!='unknown')]; sp=G.drop_duplicates('taxon_key').set_index('taxon_key'); S=np.array(sp.index); g=pd.Categorical(sp.guild).codes; v=sp.bone.values; ix=pd.Index(S); print(sp.guild.value_counts().to_dict()); print(sp.groupby('guild').bone.agg(['size','mean','std']).round(3))
F=[(l,ix.get_indexer(h.taxon_key),h.q.values) for (l,_),h in G.groupby(['landscape_id','panel_id']) if len(h)>=4 and np.ptp(h.q.values)>0]
def stat(V,within):
    num=0;W=0;per={}
    for l,i,q in F:
        x=Rk(V[:,i]); y=Rk(q)[None].repeat(1,0); c=g[i]
        if within:
            k=np.zeros((len(i),len(i)))
            for a in np.unique(c): m=c==a; k[np.ix_(m,m)]=1/m.sum()
            x=x-x@k; y=y-y@k; df=len(i)-len(np.unique(c))
        else: x=x-x.mean(1,keepdims=True); y=y-y.mean(1,keepdims=True); df=len(i)-1
        s=np.sqrt((x**2).sum(1)*(y**2).sum(1)); w=df-2
        if w<1 or (y**2).sum()<1e-9: continue
        r=np.where(s>1e-9,(x*y).sum(1)/np.maximum(s,1e-9),0); per.setdefault(l,[]).append((np.arctanh(np.clip(r,-.97,.97)),w))
    Z=[(sum(z*w for z,w in p)/sum(w for _,w in p),np.mean([w for _,w in p])) for p in per.values()]; w=np.array([b for _,b in Z]); Z=np.array([a for a,_ in Z]); return (Z*w[:,None]).sum(0)/w.sum(),Z[:,0],w
K=cm.cov_of(S); BM=rng.standard_normal((9999,len(S)))@np.linalg.cholesky(K+1e-8*np.eye(len(S))).T
within_perm=np.array([(lambda o:(o))(np.concatenate([[0]*0]) ) if False else 0 for _ in range(1)])
def shuf(inside):
    out=np.empty((9999,len(S)))
    for a in range(9999):
        p=np.arange(len(S))
        if inside:
            for c in np.unique(g): m=np.where(g==c)[0]; p[m]=rng.permutation(m)
        else: p=rng.permutation(len(S))
        out[a]=v[p]
    return out
O=[]
for nm,w,ins in(('all species',False,False),('inside feeding groups',True,True)):
    o,z,ww=stat(v[None],w); m=model(z,1.06/ww); ps=(1+(abs(stat(shuf(ins),w)[0])>=abs(o)).sum())/10000; pt=(1+(abs(stat(BM,w)[0])>=abs(o)).sum())/10000; O.append(dict(test=nm,forests=len(z),species=len(S),rho=m['rho'],lo=m['lo'],hi=m['hi'],positive=int((z>0).sum()),p_shuffle=ps,p_tree=pt))
# the other way round: feeding group after finger ratio, food as fruit eater or not
O=pd.DataFrame(O); O.to_csv('results.csv',index=False); print(O.round(4).to_string())
# variance split over species: mean rank position ~ guild, + bone
u=G.assign(r=G.groupby(['landscape_id','panel_id']).q.rank(pct=True)).groupby('taxon_key').r.mean()[S].values; X=pd.get_dummies(sp.guild,drop_first=True).astype(float).values; n=G.groupby('taxon_key').landscape_id.nunique()[S].values.astype(float)
def r2(*c): Xx=np.column_stack([np.ones(len(u)),*c]); wq=np.sqrt(n); b=np.linalg.lstsq(Xx*wq[:,None],u*wq,rcond=None)[0]; e=((u-Xx@b)**2*n).sum(); return 1-e/((u-(n*u).sum()/n.sum())**2*n).sum()
print('species level R2: bone',round(r2(v),3),'guild',round(r2(X),3),'both',round(r2(v,X),3))

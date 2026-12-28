"""python3 recheck.py : partial correlations with calibrated nulls; see the correction in PLAN.md"""
import importlib.util as U,os; sp_=U.spec_from_file_location('fr',os.path.join(os.path.dirname(os.path.abspath(__file__)),'run.py')); R0=U.module_from_spec(sp_); sp_.loader.exec_module(R0); from lib import *
def setup(p,T,ctrl=None):
    sp=np.array(sorted(set(p.a)|set(p.b))); ix=[pd.Index(sp).get_indexer(k) for k in(p.a,p.b)]; g=pd.factorize(p.f)[0]; w=np.sqrt(1/np.bincount(g)[g]); L=np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in sp]))+1e-6*np.eye(len(sp))); return sp,ix,w,L,T.loc[sp].values.astype(float),(None if ctrl is None else ctrl[sp].values.astype(float)[:,None])
def pr(x,Z,y,ix,w):
    """partial r of dy with dx given dZ; x (n,s), Z (n or 1,s,c)"""
    d=lambda V:(V[:,ix[0]]-V[:,ix[1]])*(w if V.ndim==2 else w[None,:,None]); X=d(x); Q=d(Z); Y=np.broadcast_to(y*w,X.shape); G=np.linalg.inv(np.einsum('nki,nkj->nij',Q,Q)+1e-9*np.eye(Q.shape[2])); G=np.broadcast_to(G,(len(X),)+G.shape[1:]); Q=np.broadcast_to(Q,(len(X),)+Q.shape[1:]); r=lambda V:V-np.einsum('nki,ni->nk',Q,np.einsum('nij,nj->ni',G,np.einsum('nki,nk->ni',Q,V))); a,b=r(X),r(Y); return (a*b).sum(1)/np.sqrt((a*a).sum(1)*(b*b).sum(1))
def nulls(s,n,seed=1):
    sp,ix,w,L,M,c=s; g=np.random.default_rng(seed); m=len(sp); out={}; q=np.array([g.permutation(m) for _ in range(n)]); cc=lambda k:np.zeros((k,m,0)) if c is None else np.broadcast_to(c,(k,m,c.shape[1])); W=np.linalg.cholesky(np.cov(M.T)); e=np.einsum('ij,njk->nik',L,g.standard_normal((n,m,2)))@W.T
    for j in(0,1):
        o=M[:,1-j][:,None]; Zc=np.column_stack([np.ones(m),o]+([] if c is None else [c])); res=M[:,j]-Zc@np.linalg.lstsq(Zc,M[:,j],rcond=None)[0]; u=g.standard_normal((n,m))@L.T; H=Zc@np.linalg.pinv(Zc); u=u-u@H
        Z1=np.concatenate([o[None],cc(1)],2); out[j]=dict(pair_shuffle=(M[q][:,:,j],np.concatenate([M[q][:,:,1-j][:,:,None],cc(n)],2)),pair_tree=(e[:,:,j],np.concatenate([e[:,:,1-j][:,:,None],cc(n)],2)),rest_shuffle=(res[q],Z1),rest_tree=(u,Z1))
    return out
def chunks(x,Z,y,ix,w): k=2000; return np.concatenate([pr(x[i:i+k],Z if len(Z)==1 else Z[i:i+k],y,ix,w) for i in range(0,len(x),k)])
def run(nm,p,T=R0.T3,ctrl=None,n=9999):
    s=setup(p,T,ctrl); sp,ix,w,L,M,c=s; N_=nulls(s,n); y=p.dy.values; r=dict(test=nm,species=len(sp),forests=p.f.nunique()); 
    for j,t in((0,'third'),(1,'fifth')):
        Z=np.concatenate([M[:,1-j][None,:,None]]+([] if c is None else [c[None]]),2); o=pr(M[:,j][None],Z,y,ix,w)[0]; r[t]=o
        for k,(x,z) in N_[j].items(): v=chunks(x,z,y,ix,w); r[t+'_'+k]=(1+(np.abs(v)>=abs(o)-1e-12).sum())/(n+1)
    return r
def false_rate(p,T=R0.T3,sim=200,n=399):
    """height carries phylogeny (half) and noise, no finger effect: how often is P<.05?"""
    s=setup(p,T); sp,ix,w,L,M,c=s; g=np.random.default_rng(11); N_=nulls(s,n,5); f=pd.factorize(p.f)[0]; hit={k:np.zeros(2) for k in N_[0]}; old=np.zeros(2)
    ob=(L@g.standard_normal((len(sp),n))).T
    for _ in range(sim):
        b=L@g.standard_normal(len(sp)); h=b/b.std()*.7+.7*g.standard_normal((f.max()+1,len(sp))); y=h[f,ix[0]]-h[f,ix[1]]
        for j in(0,1):
            Z=M[:,1-j][None,:,None]; o=pr(M[:,j][None],Z,y,ix,w)[0]
            for k,(x,z) in N_[j].items(): v=pr(x,z,y,ix,w); hit[k][j]+=(1+(np.abs(v)>=abs(o)).sum())/(n+1)<.05
            # the earlier test: slope, one finger evolved on its own with the raw variance
            z0=(ob-ob.mean(1,keepdims=True))/ob.std(1,keepdims=True)*M[:,j].std(); sl=lambda X:(lambda D,q:(lambda E:(E@(y*w))/(E*E).sum(1))(D-np.outer(D@q/(q@q),q)))((X[:,ix[0]]-X[:,ix[1]])*w,(M[ix[0],1-j]-M[ix[1],1-j])*w); a,v=sl(M[:,j][None])[0],sl(z0); old[j]+=(1+(np.abs(v)>=abs(a)).sum())/(n+1)<.05
    return {**{k:v/sim for k,v in hit.items()},'EARLIER one-finger slope test':old/sim}
if __name__=='__main__':
    W=pd.read_csv('../shared_plant_bone_v1/results/pairs.csv'); W=W[W.share&(W.ga!=W.gb)&W.a.isin(R0.T3.index)&W.b.isin(R0.T3.index)].rename(columns=dict(forest='f',dq='dy')); C,A,B,R=[R0.pairs(x) for x in(R0.C,R0.A,R0.B,R0.R)]
    print('false positive rate at .05 [third, fifth]'); [print('  ',nm,k,v.round(3)) for nm,p in(('fruit-eaters, earlier pairs',W),('A',A)) for k,v in false_rate(p).items()]
    t=pd.read_csv('../../database/tables/traits.csv.gz').set_index('accepted_key').tree_fruit_share.dropna(); q=lambda p,c:p[p.a.isin(c.index)&p.b.isin(c.index)]
    Q=pd.DataFrame([run('fruit-eaters, earlier pairs',W),run('fruit-eaters, all pairs',C),run('fruit-eaters, tree-fruit share held',q(W,t),ctrl=t),run('all Phyllostomidae',pd.concat([R0.pairs(R0.agg(R0.S[(R0.S.family=='Phyllostomidae')&R0.cap]))])),run('A insect-eaters, nets and sight',A),run('A, mass held',q(A,R0.mass),ctrl=R0.mass),run('B other Phyllostomidae, nets',B),run('insect-eaters, recorders',R),run('all bats, nets and sight',R0.pairs(R0.agg(pd.concat([R0.S[R0.cap&(R0.S.family!='Pteropodidae')][['region','key','y','family']],R0.sight[['region','key','y','family']]]))))]); Q.to_csv('results/partial.csv',index=False); print(Q.set_index('test').T.round(3).to_string())

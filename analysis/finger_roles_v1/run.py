"""python3 run.py : see PLAN.md"""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'../voice_open_v1')); from lib import *; os.chdir(HERE); N=9999
kk=K_.drop_duplicates('taxon_key').set_index('taxon_key').accepted_key; D=pd.read_csv('../digit_decomposition_v1/traits_direct.csv').set_index('accepted_key'); D=D.dropna(subset=['d3_rel','d5_rel']); T3=D[['d3_rel','d5_rel']]/D[['d3_rel','d5_rel']].std()
S=pd.read_csv('../complete_v1/inputs/surveys.csv'); S['key']=S.taxon_key.map(kk).fillna(S.taxon_key); S=S[S.landscape_id!='Greensboro']; S=S.rename(columns={'landscape_id':'region','q':'y'}); X=pd.read_csv('../voice_open_v1/results/no_recorder_rows.csv')
ot=~S.family.isin(['Phyllostomidae','Pteropodidae']); cap=S.method=='capture'; sight=X[X.how=='eye']
def agg(s): return s.groupby(['region','key']).agg(y=('y','mean'),family=('family','first')).reset_index()
A=agg(pd.concat([S[ot&cap][['region','key','y','family']],sight[['region','key','y','family']]])); B=agg(S[(S.family=='Phyllostomidae')&cap&(S.guild!='fruit')]); C=agg(S[(S.family=='Phyllostomidae')&cap&(S.guild=='fruit')]); R=agg(S[ot&~cap]); mass=S.dropna(subset=['mass']).drop_duplicates('key').set_index('key').mass; peak=S.dropna(subset=['peak']).drop_duplicates('key').set_index('key').peak
def pairs(d,ctrl=None):
    d=d[d.key.isin(T3.index)]; d=d if ctrl is None else d[d.key.isin(ctrl.index)]; r=[]
    for f,h in d.groupby('region'):
        k,y=h.key.values,h.y.values; r+=[(f,k[i],k[j],y[i]-y[j]) for i in range(len(k)) for j in range(i)]
    return pd.DataFrame(r,columns=['f','a','b','dy'])
def fit(p,M,ix,c=None,dy=None):
    i,j=ix; g=pd.factorize(p.f)[0]; w=np.sqrt(1/np.bincount(g)[g]); E=(M[:,i]-M[:,j])*w[None,:,None]; y=(p.dy.values if dy is None else dy)*w
    if c is not None: E=np.concatenate([E,np.broadcast_to(((c[i]-c[j])*w)[None,:,None],E.shape[:2]+(1,))],2)
    G=np.einsum('nki,nkj->nij',E,E)+1e-9*np.eye(E.shape[2]); return np.linalg.solve(G,np.einsum('nki,k->ni',E,y)[...,None])[...,0][:,:2]
def test(name,d,ctrl=None,n=N,show=True):
    p=pairs(d,ctrl); sp=np.array(sorted(set(p.a)|set(p.b))); ix=[pd.Index(sp).get_indexer(k) for k in(p.a,p.b)]; M=T3.loc[sp].values; c=None if ctrl is None else ctrl[sp].values.astype(float); o=fit(p,M[None],ix,c)[0]; g=np.random.default_rng(1); q=np.array([g.permutation(len(sp)) for _ in range(n)]); L=np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in sp]))+1e-6*np.eye(len(sp))); W=np.linalg.cholesky(np.cov(M.T)); e=np.einsum('ij,njk->nik',L,g.standard_normal((n,len(sp),2)))@W.T; z=[np.concatenate([fit(p,m,ix,c) for m in np.array_split(Q,20)]) for Q in(M[q],e)]
    k=lambda b:np.column_stack([b,(b[:,0]-b[:,1])/2]); o=k(o[None])[0]; pv=[[(1+(np.abs(u-u.mean())>=abs(v-u.mean())-1e-12).sum())/(n+1) for u,v in zip(k(b).T,o)] for b in z]
    x=dict(test=name,forests=p.f.nunique(),species=len(sp),pairs=len(p),third=o[0],fifth=o[1],opposite=o[2],p3=max(pv[0][0],pv[1][0]),p5=max(pv[0][1],pv[1][1]),p_shuffle=pv[0][2],p_tree=pv[1][2])
    if show: Q_.append(x)
    return x
Q_=[]
if __name__=='__main__':
    a=test('A insect-eaters, nets and sight',A); b=test('B Phyllostomidae not eating mainly fruit, nets',B); f=test('fruit-eating Phyllostomidae (seen)',C); test('insect-eaters, recorders (seen)',R)
    test('A, mass held',A,mass); test('B, mass held',B,mass); test('A, low voice held',A,peak); test('recorders, low voice held',R,peak); test('recorders, without horseshoe bats',R[~R.family.isin(HD)]); 
    for d,nm in((A,'A'),(R,'recorders')):
        for m in d[d.key.isin(T3.index)].family.value_counts().index[:3]: 
            if d[(d.family!=m)&d.key.isin(T3.index)].key.nunique()>=6: test(f'{nm}, without {m}',d[d.family!=m],n=1999)
    test('recorders, Vespertilionidae only',R[R.family=='Vespertilionidae'])
    Q=pd.DataFrame(Q_); Q.to_csv('results/tests.csv',index=False); pd.set_option('display.width',220); print(Q.round(3).to_string()); m=sorted([(max(x['p_shuffle'],x['p_tree']),x['test']) for x in(a,b)]); print('Holm',round(min(1,2*m[0][0]),3),m[0][1],'|',round(min(1,max(2*m[0][0],m[1][0])),3),m[1][1])
    def jack(d):
        p=pairs(d); sp=np.array(sorted(set(p.a)|set(p.b))); M=T3.loc[sp].values; o=lambda q:(lambda v:(v[0]-v[1])/2)(fit(q,M[None],[pd.Index(sp).get_indexer(k) for k in(q.a,q.b)])[0]); se=[]
        for u in('f','s'):
            J=np.array([o(p[p.f!=h] if u=='f' else p[(p.a!=h)&(p.b!=h)]) for h in(p.f.unique() if u=='f' else sp)]); n=len(J); se.append(np.sqrt((n-1)/n*((J-J.mean())**2).sum()))
        return o(p),max(se),p.f.nunique()
    v0,s0,n0=jack(C); print('fruit-eaters opposite effect',round(v0,2),'+-',round(2.07*s0,2))
    for nm,d in(('A',A),('B',B),('recorders',R)): v,s,n=jack(d); q=TD.ppf(.975,n-1); print(nm,'opposite effect',round(v,2),f'[{v-q*s:.2f}, {v+q*s:.2f}]','fruit-eaters minus this',round(v0-v,2),f'[{v0-v-q*np.hypot(s,s0):.2f}, {v0-v+q*np.hypot(s,s0):.2f}]')
    # power with an effect as large as in fruit-eaters; species noise and species x forest noise, half each, from the residual size
    g=np.random.default_rng(9); eff=np.array([f['third'],f['fifth']])
    for nm,d in(('A',A),('B',B),('recorders',R)):
        p=pairs(d); sp=np.array(sorted(set(p.a)|set(p.b))); ix=[pd.Index(sp).get_indexer(k) for k in(p.a,p.b)]; M=T3.loc[sp].values; fs=pd.factorize(p.f)[0]; sd=p.dy.std()/np.sqrt(2); qn=M[np.array([g.permutation(len(sp)) for _ in range(499)])]
        for k in(1,.5):
            hit=0
            for _ in range(200):
                s1=g.normal(0,sd*np.sqrt(.5),len(sp)); s2=g.normal(0,sd*np.sqrt(.5),(fs.max()+1,len(sp))); mu=M@eff*k; y=(mu+s1)[ix[0]]-(mu+s1)[ix[1]]+s2[fs,ix[0]]-s2[fs,ix[1]]; o=fit(p,M[None],ix,dy=y)[0]; z=fit(p,qn,ix,dy=y); o=o[0]-o[1]; z=z[:,0]-z[:,1]; hit+=(1+(np.abs(z-z.mean())>=abs(o-z.mean())).sum())/500<.05
            print('power',nm,'effect x',k,hit/200)

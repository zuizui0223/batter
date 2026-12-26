"""python3 run.py : see PLAN.md"""
from data import *; N=9999
COUNTRY={'argentina','brazil','peru','costa rica','mexico','panama','colombia','venezuela','brazil north'}
def rows(col='bin',minfood=3,P=None):
    P=P or {p:s for p,s in panels(col,4,minfood).items() if 'regional_link' not in p and p.split(' | ')[1] not in COUNTRY}; r=[]
    for p,s in P.items():
        k=sorted(s)
        for i in range(len(k)):
            for j in range(i): a,b=s[k[i]],s[k[j]]; r.append((p,k[i],k[j],len(a&b)/len(a|b),len(a&b),np.log(min(len(a),len(b))),np.log(max(len(a),len(b))),2/(len(k)-1)))
    return pd.DataFrame(r,columns=['panel','a','b','jac','shared','lo','hi','w'])
def setup(d,phy=True):
    sp=np.array(sorted(set(d.a)|set(d.b))); G=cm.cov_of(np.array([back.get(k,k) for k in sp])); ix={k:i for i,k in enumerate(sp)}; i,j=d.a.map(ix).values,d.b.map(ix).values; s=np.sqrt(d.w.values); C_=[pd.get_dummies(d.panel).values.astype(float),d[['lo','hi']].values]+([G[i,j][:,None]] if phy else []); Q=np.linalg.qr(np.column_stack(C_)*s[:,None])[0]; Q=Q[:,:np.linalg.matrix_rank(np.column_stack(C_)*s[:,None])] if Q.shape[1]==np.linalg.matrix_rank(np.column_stack(C_)*s[:,None]) else np.linalg.svd(np.column_stack(C_)*s[:,None],full_matrices=False)[0][:,:np.linalg.matrix_rank(np.column_stack(C_)*s[:,None])]
    H_=lambda M:(M*s)-((M*s)@Q)@Q.T; y=H_(d.jac.values[None])[0]; y/=np.sqrt(y@y); return sp,G,i,j,H_,y
def stat(V,S): z=S[4](np.abs(V[:,S[2]]-V[:,S[3]])); return z@S[5]/np.sqrt((z*z).sum(1))
def P2(o,z): c=z.mean(); return (1+(np.abs(z-c)>=abs(o-c)-1e-12).sum())/(len(z)+1)
R=[]
def test(name,d,val=bone,phy=True,n=N,keep=True):
    d=d[d.a.isin(val.index)&d.b.isin(val.index)]; S_=setup(d,phy); v=val[S_[0]].values; r=np.random.default_rng(1); o=stat(v[None],S_)[0]; s=stat(v[np.array([r.permutation(len(v)) for _ in range(n)])],S_); L=np.linalg.cholesky(S_[1]+1e-6*np.eye(len(v))); b=stat(r.standard_normal((n,len(v)))@L.T,S_); q=dict(test=name,panels=d.panel.nunique(),species=len(v),pairs=len(d),r=o,null=s.mean(),null_sd=s.std(),p_shuffle=P2(o,s),p_tree=P2(o,b)); 
    if keep: R.append(q)
    return q
if __name__=='__main__':
    d=rows(); d.to_csv('results/pairs.csv',index=False); test('MAIN finger ratio, plant species, same site',d); test('no phylogeny control',d,phy=False); test('body mass difference',d,mass); test('plant genera',rows('gen')); test('5 or more plants',rows('bin',5))
    f=F.groupby('accepted_key').bin.agg(set); f=f[(f.map(len)>=10)&f.index.isin(bone.index)]; test('all sites together, 10 or more plants',rows(P={'all':f.to_dict()}))
    T=pd.DataFrame(R); T.to_csv('results/tests.csv',index=False); pd.set_option('display.width',220); print(T.round(4).to_string())
    a=[(p,test('',d[d.panel!=p],n=999,keep=False)) for p in d.panel.unique()]; print('leave one site out r',round(min(q['r'] for _,q in a),3),round(max(q['r'] for _,q in a),3),'max P',max(max(q['p_shuffle'],q['p_tree']) for _,q in a))
    a=[(k,test('',d[(d.a!=k)&(d.b!=k)],n=999,keep=False)) for k in sorted(set(d.a)|set(d.b))]; [print('  without',k,round(q['r'],3),q['p_shuffle'],q['p_tree']) for k,q in a]
    # what predicts food overlap: closeness on the tree?
    S_=setup(d,False); g=S_[1][S_[2],S_[3]]; z=S_[4](g[None])[0]; o=z@S_[5]/np.sqrt(z@z); rr=np.random.default_rng(2); zz=[]
    for _ in range(4999): p=rr.permutation(len(S_[0])); q=S_[4](S_[1][p[S_[2]],p[S_[3]]][None])[0]; zz.append(q@S_[5]/np.sqrt(q@q))
    print('food overlap against shared history r',round(o,3),'P',round(P2(o,np.array(zz)),4)); print('mean Jaccard',round(d.jac.mean(),3),'pairs sharing at least one plant',round((d.shared>0).mean(),3))
    q=R[0]; print('smallest partial r reaching P<.05',round(1.96*q['null_sd'],2),'; found four times in five',round(2.8*q['null_sd'],2))

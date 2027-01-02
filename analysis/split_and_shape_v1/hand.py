"""python3 hand.py > results/hand.txt : is the joint change of hand (or wing) and height robust to the noise setting, and how many splits agree? (exploratory)"""
from tree_tools import *; rng=np.random.default_rng(101); rows=[]
def one(c,lam=None,keep=None,nb=4999,save=False):
    N,O,Z,ag=[],[],[],[]
    for d,h in H.items():
        sp=[s for s in h.index if s in X.index and np.isfinite(X[c].get(s,np.nan)) and (keep is None or keep(s))]; st=lambda v:(v-v.mean())/v.std(); y,x=st(h[sp].values),st(X.loc[sp,c].values); A=age(sp); nd,mem=nodes(A); n=len(sp); lh,lx=(fitlam(y,A),fitlam(x,A)) if lam is None else (lam,lam); cy=lambda y:contrasts(y[...,None],nd,n,lh)[...,0]; cx=lambda x:contrasts(x[...,None],nd,n,lx)[...,0]; r=lambda a,b:(a*b).sum(-1)/np.sqrt((a*a).sum(-1)*(b*b).sum(-1)); a,b=cy(y),cx(x); N.append(n-1); O.append(r(a,b)); Z.append(r(cy(rng.standard_normal((nb,n))@chol(A,lh).T),cx(rng.standard_normal((nb,n))@chol(A,lx).T)))
        if save: rows.append(pd.DataFrame(dict(data=d,age=[q[5] for q in nd],trait=np.abs(b),height=a*np.sign(b),left=[','.join(sp[k] for k in mem[q[0]]) for q in nd],right=[','.join(sp[k] for k in mem[q[1]]) for q in nd],up=np.where(b>0,'left','right'))))
    w=np.array(N)/sum(N); o=(w*np.array(O)).sum(); z=(w[:,None]*np.array(Z)).sum(0); return o,(1+(np.abs(z)>=abs(o)-1e-12).sum())/(nb+1),O,N
for c in('hand','aspect'):
    print('\n##',c); o,p,O,N=one(c,save=c=='hand'); print('fitted noise %+.3f P %.4f'%(o,p),[round(q,2) for q in O],N)
    for l in(1.,.9,.75,.5): o,p,O,_=one(c,l); print('lambda %.2f for both %+.3f P %.4f'%(l,o,p),[round(q,2) for q in O])
    fam=pd.read_csv(T+'species.csv.gz',low_memory=False).drop_duplicates('accepted_key').set_index('accepted_key').family; print('New World nets, leaf-nosed bats only',end=' '); q=dict(H); H.clear(); H['New World nets']=q['New World nets']; o,p,O,N=one(c,keep=lambda s:fam.get(s)=='Phyllostomidae'); print('%+.3f P %.4f (%d splits)'%(o,p,N[0])); H.update(q)
    o,p,O,N=one(c,keep=lambda s:fam.get(s) not in('Molossidae',)); print('without free-tailed bats %+.3f P %.4f'%(o,p),[round(q,2) for q in O])
S=pd.concat(rows); S['third']=pd.qcut(S.trait.rank(method='first'),3,labels=['small','middle','large']); S['ok']=S.height>0; print('\nsplits %d: the side with the longer-fingered hand is higher in %d (%.0f%%)'%(len(S),S.ok.sum(),100*S.ok.mean())); print(S.groupby('third',observed=False).agg(n=('ok','size'),higher=('ok','mean'),mean=('height','mean')).round(2).to_string()); print(S.groupby('data').ok.agg(['size','mean']).round(2).to_string()); S.to_csv('results/hand_splits.csv',index=False)
b=S[S.third=='large'].sort_values('trait',ascending=False).head(14); print(b[['data','age','trait','height','left','right','up']].assign(left=b.left.str.slice(0,60),right=b.right.str.slice(0,60)).round(2).to_string(index=False))
print('\n## without the genera with the largest splits')
for g in('phyllostomus','eumops','molossus','nyctalus','lasiurus'): o,p,O,N=one('hand',keep=lambda s:G(s)!=g); print('  without %-13s %+.3f P %.4f'%(g,o,p),[round(float(q),2) for q in O])
o,p,O,N=one('hand',keep=lambda s:G(s) not in('phyllostomus','phylloderma')); print('  without Phyllostomus and Phylloderma %+.3f P %.4f'%(o,p),[round(float(q),2) for q in O])

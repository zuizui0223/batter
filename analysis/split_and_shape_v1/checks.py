"""python3 checks.py > results/checks.txt : descriptive parts of PLAN.md"""
from tree_tools import *; rng=np.random.default_rng(89); NB=4999; src=open('run.py').read(); exec(src[src.index('rk=lambda'):src.index("print('## MAIN 1 and 2")],globals()); names=list(X.columns)
print('## one trait at a time: change in height against change in the trait, signed, through the origin'); S={c:[] for c in names}
for d,h in H.items():
    for c in names:
        sp=[s for s in h.index if s in X.index and np.isfinite(X[c].get(s,np.nan))]; st=lambda v:(v-v.mean())/v.std(); y,x=st(h[sp].values),st(X.loc[sp,c].values); A=age(sp); nd,_=nodes(A); n=len(sp); lh,lx=fitlam(y,A),fitlam(x,A); f=lambda y,x:(lambda a,b:(a*b).sum(-1)/np.sqrt((a*a).sum(-1)*(b*b).sum(-1)))(contrasts(y[...,None],nd,n,lh)[...,0],contrasts(x[...,None],nd,n,lx)[...,0]); o=f(y,x); z=f(rng.standard_normal((NB,n))@chol(A,lh).T,rng.standard_normal((NB,n))@chol(A,lx).T); S[c].append((n-1,o,z))
p={}
for c in names: w=np.array([s[0] for s in S[c]],float); w/=w.sum(); o=sum(a*s[1] for a,s in zip(w,S[c])); z=sum(a*s[2] for a,s in zip(w,S[c])); p[c]=(1+(np.abs(z)>=abs(o)-1e-12).sum())/(NB+1); print('  %-8s %s | together %+.2f, P %.4f'%(c,', '.join('%s %+.2f (%d)'%(d,s[1],s[0]+1) for d,s in zip(H,S[c])),o,p[c]))
m=0
for k,c in enumerate(sorted(p,key=p.get)): m=max(m,min(1,p[c]*(4-k))); print('   Holm %-8s %.4f'%(c,m))
print('\n## hand, leave one genus out (three data sets together)')
def hand(drop=None):
    N,O,Z=[],[],[]
    for d,h in H.items():
        sp=[s for s in h.index if s in X.index and np.isfinite(X.hand.get(s,np.nan)) and G(s)!=drop]; st=lambda v:(v-v.mean())/v.std(); y,x=st(h[sp].values),st(X.loc[sp,'hand'].values); A=age(sp); nd,_=nodes(A); n=len(sp); lh,lx=fitlam(y,A),fitlam(x,A); f=lambda y,x:(lambda a,b:(a*b).sum(-1)/np.sqrt((a*a).sum(-1)*(b*b).sum(-1)))(contrasts(y[...,None],nd,n,lh)[...,0],contrasts(x[...,None],nd,n,lx)[...,0]); N.append(n-1); O.append(f(y,x)); Z.append(f(rng.standard_normal((1999,n))@chol(A,lh).T,rng.standard_normal((1999,n))@chol(A,lx).T))
    w=np.array(N)/sum(N); o=(w*np.array(O)).sum(); z=(w[:,None]*np.array(Z)).sum(0); return o,(1+(np.abs(z)>=abs(o)).sum())/2000
al=pd.Series([G(s) for h in H.values() for s in h.index]).value_counts(); print(', '.join('%s %+.2f (%.3f)'%(g,*hand(g)) for g in al.index[:12]))
own={s for s in X.index if OWN.hand.get(s,False)}; HH=dict(H); 
for d in H: H[d]=H[d][[s for s in H[d].index if s in own]]
print('only species with their own hand measurement: %+.2f (P %.3f), species %s'%(*hand(),[len(v) for v in H.values()])); H.update(HH)
print('\n## close relatives (under 10 Ma): does more overlap on the map go with a larger gap in height?')
for d,h in H.items():
    sp=[s for s in h.index if len(rng_of(s))>0]; A=age(sp); P,Q=HV(sp,np.clip(h[sp].values,0,1)); i,j=np.triu_indices(len(sp),1); y=A[i,j]<10; gap=np.abs(h[sp].values[i]-h[sp].values[j]); o=np.corrcoef(rankdata(-P[i,j][y]),rankdata(gap[y]))[0,1]; z=[]
    for _ in range(1999): q=rng.permutation(len(sp)); v=h[sp].values[q]; z.append(np.corrcoef(rankdata(-P[i,j][y]),rankdata(np.abs(v[i]-v[j])[y]))[0,1])
    print('  %-16s pairs %3d rank r %+.2f P %.3f'%(d,y.sum(),o,(1+(np.abs(z)>=abs(o)).sum())/2000))

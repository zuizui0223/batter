"""python3 recheck2.py : error rates and leave-one-out for the groups that remain; single-trait tests of shared_plant_bone_v1 again"""
import recheck as K; from recheck import *
B=R0.pairs(R0.B); PH=R0.pairs(R0.agg(R0.S[(R0.S.family=='Phyllostomidae')&R0.cap]))
print('B species',sorted(set(B.a)|set(B.b)))
for nm,p in(('B',B),('all Phyllostomidae',PH)): r=false_rate(p); print('false positive rate',nm,{k:v.round(3).tolist() for k,v in r.items() if k in('pair_tree','rest_tree','pair_shuffle')},flush=True)
for nm,p in(('B',B),('all Phyllostomidae',PH)):
    for u in('species','genus','forest'):
        z=[]; ge=lambda c:c.str.split('_').str[0]
        for h in(sorted(set(p.a)|set(p.b)) if u=='species' else sorted(set(ge(p.a))|set(ge(p.b))) if u=='genus' else p.f.unique()):
            q=p[(p.a!=h)&(p.b!=h)] if u=='species' else p[(ge(p.a)!=h)&(ge(p.b)!=h)] if u=='genus' else p[p.f!=h]; x=run('',q,n=1999); z.append((x['third'],x['third_pair_tree'],x['fifth'],x['fifth_pair_tree'],h))
        print(nm,'leave one',u,'out: third',round(min(v[0] for v in z),2),'to',round(max(v[0] for v in z),2),'largest P',max((v[1],v[4]) for v in z),'| fifth',round(min(v[2] for v in z),2),'to',round(max(v[2] for v in z),2),'largest P',max((v[3],v[4]) for v in z),flush=True)
# between fruit-eaters and others left out: does each part of the family show it, forests in common removed? families of pairs within B only are new species
print(pd.DataFrame([run('B, mass held',B[B.a.isin(R0.mass.index)&B.b.isin(R0.mass.index)],ctrl=R0.mass),run('all Phyllostomidae, mass held',PH[PH.a.isin(R0.mass.index)&PH.b.isin(R0.mass.index)],ctrl=R0.mass)]).set_index('test').T.round(3).to_string())
# one trait (ratio): is the slope test of shared_plant_bone_v1 calibrated?
W=pd.read_csv('../shared_plant_bone_v1/results/pairs.csv'); W=W[W.share&(W.ga!=W.gb)]; ra=R0.D.ratio; W=W[W.a.isin(ra.index)&W.b.isin(ra.index)].reset_index(drop=True); g=np.random.default_rng(2); sp=np.array(sorted(set(W.a)|set(W.b))); ix=[pd.Index(sp).get_indexer(k) for k in(W.a,W.b)]; f=pd.factorize(W.forest)[0]; w=1/np.bincount(f)[f]; L=np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in sp]))+1e-6*np.eye(len(sp))); v=ra[sp].values; v=(v-v.mean())/v.std(); V=(L@g.standard_normal((len(sp),999))).T; V=(V-V.mean(1,keepdims=True))/V.std(1,keepdims=True); Ps=v[np.array([g.permutation(len(sp)) for _ in range(999)])]
def st(Q,y,r): D=Q[:,ix[0]]-Q[:,ix[1]]; a=(D*w)@y; return a/np.sqrt((D*D)@w) if r else a/((D*D)@w)
h={}
for _ in range(400):
    b=L@g.standard_normal(len(sp)); u=b/b.std()*.7+.7*g.standard_normal((f.max()+1,len(sp))); y=u[f,ix[0]]-u[f,ix[1]]
    for r in(0,1):
        for nm,Q in(('shuffle',Ps),('tree',V)): h[(r,nm)]=h.get((r,nm),0)+((1+(np.abs(st(Q,y,r))>=abs(st(v[None],y,r)[0])).sum())/1000<.05)
print('one-trait false positive rate',{('correlation ' if k[0] else 'slope ')+k[1]:n/400 for k,n in h.items()}); y=W.dq.values
print('ratio, different genera sharing a plant:',{('correlation ' if r else 'slope ')+nm:round((1+(np.abs(st(Q,y,r))>=abs(st(v[None],y,r)[0])).sum())/1000,3) for r in(0,1) for nm,Q in(('shuffle',Ps),('tree',V))})

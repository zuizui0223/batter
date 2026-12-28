"""python3 run.py : see PLAN.md"""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'../voice_open_v1')); from lib import *; os.chdir(HERE); N=9999
DB='../../database/tables/'; kk=K_.drop_duplicates('taxon_key').set_index('taxon_key').accepted_key; tr=pd.read_csv(DB+'traits.csv.gz').set_index('accepted_key'); dg=pd.read_csv('../digit_decomposition_v1/traits_direct.csv').set_index('accepted_key')
S=pd.read_csv('../complete_v1/inputs/surveys.csv'); S['key']=S.taxon_key.map(kk).fillna(S.taxon_key); S=S[(S.method=='capture')&(S.guild=='fruit')&(S.family=='Phyllostomidae')&(S.landscape_id!='Greensboro')].copy(); S.loc[S.bone_level>3,'bone']=np.nan
tv=pd.read_csv(DB+'trait_values.csv.gz',low_memory=False); ct=tv[(tv.trait=='digit3_over_digit5')&tv.source.str.contains('Orkney')]; ct=ct.assign(l=np.log(ct.value)).groupby('accepted_key').l.agg(list); S.loc[[k in ct.index and np.isfinite(b) and min(abs(b-x) for x in ct[k])<2e-4 for k,b in zip(S.key,S.bone)],'bone']=np.nan
F=pd.read_csv(DB+'food_links.csv.gz',low_memory=False); F=F[F.food_kind.isin(['plant','plant, fruit','plant, seed'])&F.food.notna()].copy(); cnt=[c for c in F.columns if c in('count','n','records','value','frequency')]; 
for c in cnt: x=pd.to_numeric(F[c],errors='coerce'); F=F[~(x<=0)]
F['bin']=F.food.str.replace('_',' ').str.strip().str.extract(r'^([A-Z][a-z]+ [a-z][a-z-]+)(?:\s|$)')[0]; F=F[F.bin.notna()&~F.bin.str.split().str[1].isin(['sp','spp','cf','aff','indet','unknown'])]; food=F.groupby('accepted_key').bin.agg(set); food=food[food.map(len)>=3]
F['pl']=F.study.fillna(F.source).astype(str).str.lower()+'|'+F.locality.astype(str).str.lower(); site={}
for p,h in F[F.locality.notna()].groupby('pl'): 
    q=h.groupby('accepted_key').bin.agg(set)
    for a in q.index:
        for b in q.index:
            if a<b and q[a]&q[b]: site[(a,b)]=1
d=S.groupby(['landscape_id','key']).agg(q=('q','mean'),bone=('bone','first')).reset_index().dropna(subset=['bone']); d=d[d.key.isin(food.index)]; LOW={'carollia','rhinophylla','sturnira'}
r=[]
for f,h in d.groupby('landscape_id'):
    h=h.sort_values('key')
    for i in range(len(h)):
        for j in range(i): b,a=h.iloc[i],h.iloc[j]; ga,gb=a.key.split('_')[0],b.key.split('_')[0]; r.append((f,a.key,b.key,ga,gb,a.q-b.q,bool(food[a.key]&food[b.key]),(a.key,b.key) in site))
P=pd.DataFrame(r,columns=['forest','a','b','ga','gb','dq','share','site']); P['low']=P.ga.isin(LOW).astype(int)+P.gb.isin(LOW).astype(int); P.to_csv('results/pairs.csv',index=False); bone=d.drop_duplicates('key').set_index('key').bone; bz=bone/bone.std()
print('pairs in the same forest',len(P),'share a plant',int(P.share.sum()),'do not',int((~P.share).sum()),'| forests',P.forest.nunique(),'species',len(bone)); print('pairs shared at one study site',int(P.site.sum()))
Q=[]
def slope(p,V,X2=None):
    sp=np.array(sorted(set(p.a)|set(p.b))); ix={k:i for i,k in enumerate(sp)}; i,j=p.a.map(ix).values,p.b.map(ix).values; g=pd.factorize(p.forest)[0]; w=1/np.bincount(g)[g]; y=p.dq.values
    D=V[:,i]-V[:,j]
    if X2 is not None: x2=X2[i]-X2[j]; y=y-x2*((w*x2*y).sum()/(w*x2*x2).sum()); D=D-np.outer((D*w)@x2/(w*x2*x2).sum(),x2)
    return (D*w)@y/((D*D)@w)
def test(name,p,main=False,ctrl=None,val=None,n=N,quiet=False):
    p=p.copy(); val=bz if val is None else val
    if ctrl is not None: p=p[p.a.isin(ctrl.index)&p.b.isin(ctrl.index)]
    sp=np.array(sorted(set(p.a)|set(p.b))); v=val[sp].values.astype(float); X2=None if ctrl is None else ctrl[sp].values.astype(float); g=np.random.default_rng(1); L=np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in sp]))+1e-6*np.eye(len(sp))); o=slope(p,v[None],X2)[0]; s=slope(p,v[np.array([g.permutation(len(v)) for _ in range(n)])],X2); b=g.standard_normal((n,len(v)))@L.T; b=(b-b.mean(1,keepdims=True))/b.std(1,keepdims=True)*v.std(); b=slope(p,b,X2); pv=lambda z:(1+(np.abs(z-z.mean())>=abs(o-z.mean())-1e-12).sum())/(n+1)
    dv=p.a.map(val).values-p.b.map(val).values; t=np.abs(dv)>=np.quantile(np.abs(dv),2/3); u=t&(p.dq.values!=0); big=p[t].assign(up=np.sign(dv[t])*p.dq[t]); x=dict(test=name,forests=p.forest.nunique(),species=len(sp),pairs=p.groupby(['a','b']).ngroups,rows=len(p),slope=o,p_shuffle=pv(s),p_tree=pv(b),higher=(np.sign(dv[u])==np.sign(p.dq.values[u])).mean(),gap=big.groupby('forest').up.mean().mean(),main=main)
    if not quiet: Q.append(x)
    return x
A=P[P.share]; X=A[A.ga!=A.gb]; tree=tr.tree_fruit_share.dropna(); tree=tree/tree.std()
test('1 different genera sharing a plant',X,True); test('2 tree-fruit bats only, different genera',X[X.low==0],True); test('3 low-fruit against tree-fruit bats',X[X.low==1],True); test('2b tree-fruit bats only, all pairs',A[A.low==0]); test('low-fruit bats only, all pairs',A[A.low==2]) if (A.low==2).sum()>10 else None
test('4a different genera, species with tree-fruit share',X[X.a.isin(tree.index)&X.b.isin(tree.index)]); test('4b the same, tree-fruit share held',X,ctrl=tree); test('4c tree-fruit share itself',X[X.a.isin(tree.index)&X.b.isin(tree.index)],val=tree); test('4d tree-fruit share, bone held',X[X.a.isin(tree.index)&X.b.isin(tree.index)],val=tree,ctrl=bz)
test('5 plant shared at the same site',X[X.site]); test('5b the same, tree-fruit bats only',X[X.site&(X.low==0)]); test('same genus',A[A.ga==A.gb])
z=lambda s:s/s.std(); d3,d5=z(dg.d3_rel.dropna()),z(dg.d5_rel.dropna()); dd=d3.index.intersection(d5.index); W=X[X.a.isin(dd)&X.b.isin(dd)]; test('6a third finger, fifth held',W,val=d3,ctrl=d5); test('6b fifth finger, third held',W,val=d5,ctrl=d3); W0=W[W.low==0]; test('6c third finger, tree-fruit bats',W0,val=d3,ctrl=d5); test('6d fifth finger, tree-fruit bats',W0,val=d5,ctrl=d3)
Q=pd.DataFrame(Q); m=Q[Q.main].copy(); m['p']=m[['p_shuffle','p_tree']].max(axis=1); m=m.sort_values('p'); m['holm']=np.minimum(1,np.maximum.accumulate(m.p.values*np.arange(len(m),0,-1))); Q['holm']=m.holm.reindex(Q.index); Q.to_csv('results/tests.csv',index=False); pd.set_option('display.width',230); print(Q.drop(columns='main').round(3).to_string())
for nm,p in(('different genera',X),('tree-fruit bats',X[X.low==0])):
    print('leave one genus out,',nm)
    for g in sorted(set(p.ga)|set(p.gb)): q=p[(p.ga!=g)&(p.gb!=g)]; x=test('',q,n=1999,quiet=True); print(f"   {g:14s} {x['slope']:+.3f} P {x['p_shuffle']:.3f}/{x['p_tree']:.3f} species {x['species']}")
print(pd.DataFrame(dict(bone=bone,mean_share=d.groupby('key').q.mean(),forests=d.groupby('key').size(),tree_fruit=tr.tree_fruit_share.reindex(bone.index))).sort_values('bone').round(2).to_string())

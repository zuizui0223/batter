"""python3 fingers.py : is the opposite effect of the third and fifth fingers stable? also tree-fruit share held"""
from run import *
print('\n=== fingers'); c=pd.DataFrame(dict(d3=d3,d5=d5)).loc[sorted(set(W.a)|set(W.b))]; print('correlation of the two fingers',round(c.d3.corr(c.d5),2)); raw=test('',W,val=d3,quiet=True),test('',W,val=d5,quiet=True); print('alone: third',round(raw[0]['slope'],3),raw[0]['p_shuffle'],raw[0]['p_tree'],'fifth',round(raw[1]['slope'],3),raw[1]['p_shuffle'],raw[1]['p_tree'])
for nm,v,u in(('third, fifth held',d3,d5),('fifth, third held',d5,d3)):
    x=test('',W,val=v,ctrl=u,quiet=True); print(nm,round(x['slope'],3),'P',x['p_shuffle'],x['p_tree']); o=[]
    for col,items in(('genus',sorted(set(W.ga)|set(W.gb))),('forest',W.forest.unique()),('species',sorted(set(W.a)|set(W.b)))):
        z=[]
        for g in items: q=W[(W.ga!=g)&(W.gb!=g)] if col=='genus' else W[W.forest!=g] if col=='forest' else W[(W.a!=g)&(W.b!=g)]; y=test('',q,val=v,ctrl=u,n=1999,quiet=True); z.append((y['slope'],max(y['p_shuffle'],y['p_tree']),g))
        print('   leave one',col,'slope',round(min(z)[0],3),'to',round(max(z)[0],3),'largest P',max(z,key=lambda t:t[1])[1:])
both=pd.concat([d3.rename('d3'),d5.rename('d5'),tree.rename('t')],axis=1).dropna(); q=W[W.a.isin(both.index)&W.b.isin(both.index)]; w=1/q.groupby('forest').a.transform('size'); D=both.loc[q.a].values-both.loc[q.b].values
def ls(X): return np.linalg.lstsq(X*np.sqrt(w.values)[:,None],q.dq.values*np.sqrt(w.values),rcond=None)[0]
print('plain weighted regression: fingers only',ls(D[:,:2]).round(3),'with tree-fruit share',ls(D).round(3))
sp=np.array(sorted(set(q.a)|set(q.b))); g=np.random.default_rng(7); L=np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in sp]))+1e-6*np.eye(len(sp))); T2=both.loc[sp].values; ia,ib=[pd.Index(sp).get_indexer(k) for k in(q.a,q.b)]; o=ls(D)
for j,nm in((0,'third'),(1,'fifth')):
    z,b=[],[]
    for _ in range(4999): M=T2.copy(); M[:,j]=M[g.permutation(len(sp)),j]; z.append(ls(M[ia]-M[ib])[j]); M=T2.copy(); e=L@g.standard_normal(len(sp)); M[:,j]=(e-e.mean())/e.std()*T2[:,j].std(); b.append(ls(M[ia]-M[ib])[j])
    print(nm,'finger with the other finger and tree-fruit share held',round(o[j],3),'P',[round((1+(np.abs(np.array(k))>=abs(o[j])).sum())/5000,4) for k in(z,b)])

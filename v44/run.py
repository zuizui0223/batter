"""Joint holdout by forest and both members of the species pair."""
from pathlib import Path
import io,base64,sys,itertools
import numpy as np,pandas as pd
from scipy.linalg import cho_factor,cho_solve,helmert,null_space
from scipy.optimize import minimize
from functools import lru_cache
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parent/'v27'))
from common import raw,clean,rate
src=p.parent/'v43'
a=pd.read_csv(src/'audit.csv').query('usable').set_index('key')
assert a.index.is_unique
d=raw.query('count_total>=5 and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0').copy()
d['strict']=d.index.isin(clean.index)
d=d.drop(columns=['genus']).join(a,on='taxon_key',how='inner')
d['genus']=d.sp.str.split('_').str[0]
d['obs']=rate(d.upper_count,d.count_total,d.effort_ratio)
d=d.sort_values(['panel_id','sp'])
assert not d.duplicated(['sp','panel_id']).any()
tr=np.load(io.BytesIO(base64.decodebytes((src/'tree.b64').read_bytes())))
names=pd.Index(tr['names']);i,j=np.triu_indices(len(names),1)
ages=tr['v'][tr['code']]
K=np.eye(len(names))
K[i,j]=K[j,i]=(1-ages/ages.max(axis=1)[:,None]).mean(axis=0)
@lru_cache(None)
def H(n):return helmert(n)
def fit(X,y,Z,K):
    U,s,V=np.linalg.svd(X,full_matrices=False)
    k=(s>1e-8).sum()
    R=V[:k].T/s[:k]
    X=U[:,:k]
    # Orthogonal residual contrasts. Directions perpendicular to Z have unit variance.
    B=null_space(X.T)
    r=B.T@y
    T=B.T@Z
    u,s,_=np.linalg.svd(T,full_matrices=False)
    u=u[:,s>1e-8]
    A=u.T@T;v=u.T@r
    rest=np.sum((r-u@v)**2)
    D=np.stack([A@K@A.T,A@A.T])
    I=np.eye(len(v))
    def obj(h):
        L=cho_factor(I+h[0]*D[0]+h[1]*D[1])
        inv=cho_solve(L,I);w=inv@v
        var=(v@w+rest)/len(r)
        return 2*np.log(np.diag(L[0])).sum()+len(r)*np.log(var),np.einsum('ij,kij->k',inv-np.outer(w,w)/var,D)
    opt=minimize(obj,[.25,.25],jac=True,bounds=[(0,None)]*2,method='L-BFGS-B',options={'maxls':60})
    assert opt.success,opt.message
    G=opt.x[0]*K+opt.x[1]*np.eye(len(K))
    L=cho_factor(np.eye(len(y))+Z@G@Z.T)
    W=cho_solve(L,X)
    b=np.linalg.solve(X.T@W,W.T@y)
    pred=G@Z.T@cho_solve(L,y-X@b)
    return R@b,pred,V[:k].T@V[:k]
def run(label,b,controls,levels):
    t=b.drop_duplicates('sp').set_index('sp').sort_index()
    ix=names.get_indexer(t.tree)
    assert min(ix)>=0 and len(set(ix))==len(t)
    mat=K[ix][:,ix]
    E=np.eye(len(t))
    S=np.log(t.ratio.values)
    A=t[['fruit','invert','nectar']].values
    detail=pd.get_dummies(t.detail,dtype=float).values
    if controls=='air':A=np.c_[A,t.air.values]
    elif controls=='detail':A=np.c_[A,detail]
    else:A=detail
    panels=[];pairs=[]
    for panel,g in b.groupby('panel_id'):
        if g.obs.nunique()<2:continue
        f=g.landscape_id.iloc[0]
        ids=t.index.get_indexer(g.sp)
        obs=g.obs.values
        panels.append((panel,f,ids,obs))
        for i,j in itertools.combinations(range(len(ids)),2):
            if obs[i]!=obs[j]:pairs.append((panel,f,ids[i],ids[j],np.sign(obs[i]-obs[j]),g.method.iloc[0]))
    print(label,len(t),len(panels),len(pairs),flush=True)
    rows=[]
    for level in levels:
        groups=t.genus.values if level=='genus' else t.index.values
        cache={}
        for panel,f,i,j,ytest,method in pairs:
            excluded=() if level=='forest' else tuple(sorted({groups[i],groups[j]}))
            key=f,excluded
            if key not in cache:
                keep=~np.isin(groups,excluded)
                zs=[];ys=[]
                for pn,forest,ids,obs in panels:
                    if forest==f:continue
                    val=obs[keep[ids]]
                    idx=ids[keep[ids]]
                    if len(val)<2 or val.min()==val.max():continue
                    # Rerank after removing the test taxa, including panels in other forests.
                    delta=np.sign(val[:,None]-val[None,:])
                    ys.append(H(len(val))@(delta.sum(1)/(2*(len(val)-1))))
                    zs.append(H(len(val))@E[idx])
                Z=np.vstack(zs);y=np.concatenate(ys)
                used=(abs(Z).sum(0)>0)
                assert not np.any(used&~keep)
                s=(S-S[used].mean())/S[used].std()
                models=[]
                for M in [A,np.c_[A,s]]:
                    bt,random,P=fit(Z@M,y,Z,mat)
                    models.append((M@bt,M@bt+random,M@(np.eye(len(bt))-P)))
                cache[key]=models
            models=cache[key]
            ok=all(np.linalg.norm(r[i]-r[j])<1e-7 for _,_,r in models)
            vals=[]
            for fx,cond,_ in models:
                for pred in [fx,cond]:vals.append(.5+.5*ytest*np.sign(np.round(pred[i]-pred[j],10)) if ok else np.nan)
            rows.append([label,level,panel,f,method,t.index[i],t.index[j],t.genus.iloc[i]==t.genus.iloc[j],t.detail.iloc[i]==t.detail.iloc[j],ok,*vals])
    return pd.DataFrame(rows,columns='model holdout panel forest method first second same_genus same_detail ok fixed0 cond0 fixed1 cond1'.split())
d['air']=d['mode'].isin(['aerial','trawl']).astype(float)
q=d[d.diet_ok]
specs=[('main',q,'air',['forest','species','genus']),('detailed',q,'detail',['forest','species','genus']),('broad',d,'group',['species','genus']),('strict',q[q.strict],'air',['species','genus'])]
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=4) as pool:
        results=[pool.submit(run,*args) for args in specs]
        out=pd.concat([x.result() for x in results],ignore_index=True)
    out.to_csv(p/'predictions.csv',index=False)

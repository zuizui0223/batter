"""How much stability is expected if species-specific upper odds are constant?"""
import sys
from itertools import combinations
import numpy as np
import pandas as pd
from records import records,panels,forest,stability,KEY,HERE,save
sys.path.insert(0,str(HERE.parent))
from sampler import draw

B=19999
SEED=2026121810


def reference(x,p,model='counts',reps=B):
    # Unique species x panel counts are drawn just once in each replicate.
    t=forest(p)
    k=stability(t)
    tid=pd.MultiIndex.from_frame(t[KEY+["target"]])
    g=tid.get_indexer(pd.MultiIndex.from_frame(p[KEY+["target"]]))
    valid=g>=0
    a,b=p.loc[valid,["i","j"]].values.T
    g=g[valid]
    mult=t.panels.to_numpy()
    assert (np.bincount(g)==mult).all()
    pid=pd.MultiIndex.from_frame(k[KEY])
    idx=pid.get_indexer(pd.MultiIndex.from_frame(t[KEY]))
    assert idx.min()>=0
    # Linear map from observed pairwise forest agreement to the reported statistics.
    c=k.delta.values-k.delta.mean()
    components={"mean":np.full(len(k),1/len(k)),"per_0.1":.1*c/(c@c)}
    for i in range(1,5):
        keep=(k.quartile==i).astype(float)
        components["Q"+str(i)]=keep/keep.sum()
    components["Q4-Q1"]=components["Q4"]-components["Q1"]
    M=pd.DataFrame(components)
    links=[(i,j) for h in range(len(k)) for i,j in combinations(np.flatnonzero(idx==h),2)]
    assert len(links)==sum(k.forests*(k.forests-1)//2)
    i,j=np.array(links).T
    coef=(M.to_numpy()/np.bincount(idx[i])[:,None])[idx[i]]
    n=x.n.to_numpy(dtype=int)
    def stats(u):
        # A common effort ratio per panel means that ordering uses raw cross-products.
        if model=='counts':
            signs=np.sign(u[:,a]*n[b]-u[:,b]*n[a])
        else:
            # Already effort-adjusted upper percentages shuffled within each species.
            signs=np.sign(np.round(u[:,a]-u[:,b],10))
        panel_idx=np.arange(len(u))[:,None]*len(t)+g
        S=np.bincount(panel_idx.ravel(),weights=signs.ravel(),minlength=len(u)*len(t)).reshape(len(u),len(t))/mult
        return (50+50*S[:,i]*S[:,j])@coef
    obs=stats((x.U if model=='counts' else x.y).to_numpy()[None,:])[0]
    np.testing.assert_allclose(obs,k.score@M)
    if model=='counts':
        U=draw(x.n,x.U,x.r,x.name,reps,SEED)
    elif model=='shuffle':
        rng=np.random.default_rng(SEED+1)
        U=np.tile(x.y.to_numpy(),(reps,1))
        for _,v in x.groupby("name"):
            U[:,v.index]=rng.permuted(U[:,v.index],axis=1)
    else:
        raise ValueError(model)
    sims=np.vstack([stats(U[j:j+256]) for j in range(0,reps,256)])
    rows=[]
    for name,v,y in zip(M.columns,obs,sims.T):
        lo=(1+(y<=v+1e-10).sum())/(reps+1)
        hi=(1+(y>=v-1e-10).sum())/(reps+1)
        rows.append(dict(metric=name,draws=reps,observed=v,expected=y.mean(),excess=v-y.mean(),
                         q025=np.quantile(y,.025),q975=np.quantile(y,.975),
                         p_lower=lo,p_upper=hi,p_two=min(1,2*min(hi,lo))))
    return pd.DataFrame(rows)


if __name__=="__main__":
    x=records()
    p=panels(x)
    z=reference(x,p)
    save(z,"conditional")
    print(z.round(4).to_string(index=False))

    # Additional comparisons after inspecting the constant-odds model.
    out=[]
    for name,sub in [('main',x),('one_panel_forests',x[x.forest!='Madre_Selva']),
                     ('without_lituratus',x[x.name!='artibeus_lituratus']),
                     ('ten',x[x.n>=10]),('verified_zeros',x[x.flag==0])]:
        sub=sub.reset_index(drop=True)
        raw=panels(sub)
        for m in ['counts','shuffle']:
            tab=z if m=='counts' and name=='main' else reference(sub,raw,m,B if name=='main' else 4999)
            out.append(tab.assign(scenario=name,model=m,pairs=len(stability(forest(raw)))))
    save(pd.concat(out,ignore_index=True),'null_sensitivity')

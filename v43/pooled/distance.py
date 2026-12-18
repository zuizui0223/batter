"""Post hoc check of the C. perspicillata exception highlighted in v43."""
from itertools import combinations
from math import comb
import numpy as np
import pandas as pd
from model import dataset, predict, write, OUT


def fit(b, i, train):
    assert i not in train
    X=b.features()
    z=X[train]
    y=b.response[train]
    C=z-z.mean(axis=0)
    slopes=np.linalg.solve(C.T@C+2*np.eye(C.shape[1]), C.T@(y-y.mean()))
    def estimate(t):
        return np.clip(y.mean()+(X[t]-z.mean(axis=0))@slopes,0,100)
    order=np.argsort(b.km[i,train],kind="stable")
    near=train[order[0]]
    return y.mean(),estimate(i),estimate(near),near


def run():
    blocks=dataset()
    all_pred=[]
    for b in blocks:
        for i,f in enumerate(b.sites):
            tr=np.flatnonzero(b.sites!=f)
            base,real,proxy,near=fit(b,i,tr)
            all_pred.append(dict(species=b.name,forest=f,observed=b.response[i],base=base,pred=real,
                                 nearest=b.sites[near],nearest_km=b.km[i,near],proxy=proxy,
                                 any_here=int(b.any_panel[i,0]>0),any_near=int(b.any_panel[near,0]>0)))
    p=pd.DataFrame(all_pred)
    ref=pd.read_csv(OUT/"forecasts.csv")
    assert (p[["species","forest"]].values==ref[["species","forest"]].values).all()
    np.testing.assert_allclose(p.pred,ref.pred,rtol=0,atol=1e-8)
    for key in ["base","pred","proxy"]:
        p["mae_"+key]=abs(p[key]-p.observed)
    write(p,"nearest_proxy")
    b=next(b for b in blocks if b.name=="carollia_perspicillata")
    status=b.any_panel[:,0]>0
    assert np.array_equal(status,b.design[:,list(b.labels).index("carollia_brevicauda")]>0)
    assert len(status)==10 and sum(status)==5
    assert (b.km[status][:,~status]<=1500).sum()==1
    rows=[]
    for radius in (0,500,1000,1500,2000):
        check=predict([b],buffer=radius).set_index("forest")
        for i,f in enumerate(b.sites):
            other=np.flatnonzero(b.sites!=f)
            kept=[j for j in other if b.km[i,j]>=radius]
            assert len(kept)>=2
            base,real,proxy,nearest=fit(b,i,kept)
            np.testing.assert_allclose([base,real],check.loc[f,["base","pred"]].to_numpy(float),atol=1e-8)
            y=b.response[i]
            vals=[]
            for sub in combinations(other,len(kept)):
                b0,b1,_,_=fit(b,i,list(sub))
                vals.append(abs(y-b0)-abs(y-b1))
            assert len(vals)==comb(len(other),len(kept))
            rows.append(dict(radius_km=radius,forest=f,n_train=len(kept),active=int(check.at[f,"active"]>0),
                             observed=y,base=base,pred=real,mae_base=abs(y-base),mae_pred=abs(y-real),
                             gain=abs(y-base)-abs(y-real),subsets=len(vals),mean_gain_same_n=np.mean(vals)))
    h=pd.DataFrame(rows)
    write(h,"carollia_folds")
    results=h.groupby("radius_km").agg(forests=("forest","size"),active=("active","sum"),
                avg_n=("n_train","mean"),mae_base=("mae_base","mean"),mae_pred=("mae_pred","mean"),
                gain=("gain","mean"),mean_gain_same_n=("mean_gain_same_n","mean")).reset_index()
    write(results,"carollia_distance")
    print(results.round(4).to_string(index=False))
    for z in [p,p[p.species==b.name]]:
        print(len(z),z.groupby("forest")[["mae_base","mae_pred","mae_proxy"]].mean().mean().round(5).to_dict())


if __name__=="__main__":
    run()

"""Independent Python replay of DIGIT_TRANSFER_RESULTS_20261204.json.

Run from any cwd: python replay_digit_transfer.py
Requirements: numpy, pandas. No downloads or refitting of hyperparameters.
The original analysis was executed in JS. This separate replay checks the
archived forest-level predictions' aggregate scores and support counts.
"""
from pathlib import Path
import json
from itertools import combinations
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
F=pd.read_csv(HERE.parent/"field_inventory.csv")
T=pd.read_csv(HERE/"castillo2020_table1_means.csv")
with np.load(HERE.parent/"node_ages.npz") as z:
    names=list(z["names"])
    ages=z["ages_ma"]
K=(1-ages/ages.max(axis=(1,2),keepdims=True)).mean(axis=0)
K=pd.DataFrame(K,index=names,columns=names)
aliases={"artibeus_anderseni":"dermanura_anderseni",
         "artibeus_cinereus":"dermanura_cinerea",
         "artibeus_glaucus":"dermanura_glauca",
         "artibeus_gnomus":"dermanura_gnoma"}
def genus(s):return s.split("_")[0]
def supported(f,keys):
    return f.loc[f.groupby(keys).species.transform("size")>=2].copy()
def scenario(conf):
    t=T.loc[(T.n>=conf["specimens"]) & (conf["flagged"] | T.flag.eq("ok"))].copy()
    if conf["alias"]:t["species"]=t.species.replace(aliases)
    assert t.species.is_unique
    t=t.set_index("species")
    traits=np.log(pd.DataFrame({"FL":t.FL,"D3":t.LD3/t.FL,"D5":t.LD5/t.FL}))
    f=F.loc[F.forest.ne("PedrasGrandes") & F.records.ge(conf["cutoff"]) &
            F.tree_match & F.species.isin(names) & F.species.isin(t.index)].copy()
    f=supported(f,["method","forest","condition"])
    f["y"]=np.log((f.high+.5)/(f.low+.5))
    f["genus"]=f.species.map(genus)
    spp=sorted(f.species.unique())
    L=pd.DataFrame(np.linalg.cholesky(K.loc[spp,spp].values+1e-8*np.eye(len(spp))),index=spp)
    out={}
    def fit(train,test,k):
        donors=traits.loc[sorted(train.species.unique())].iloc[:,:k]
        tf=(traits.loc[spp].iloc[:,:k]-donors.mean())/donors.std(ddof=0).replace(0,1)
        X=np.c_[L.values,tf.values]
        lookup={s:i for i,s in enumerate(spp)}
        D=X.shape[1]
        A=np.eye(D);b=np.zeros(D)
        for _,fr in train.groupby("forest"):
            for _,g in fr.groupby("condition"):
                x=X[[lookup[s] for s in g.species]]
                x=x-x.mean(axis=0);y=g.y.values-g.y.mean()
                w=len(train)/(train.forest.nunique()*fr.condition.nunique()*len(g))
                A+=w*x.T@x;b+=w*x.T@y
        pred=X@np.linalg.solve(A,b)
        return dict(zip(spp,pred))
    for method,rr in f.groupby("method"):
        for split in ("forest","species","genus"):
            for forest,test in rr.groupby("forest"):
                train=rr.loc[rr.forest.ne(forest)].copy()
                if split!="forest":train=train.loc[~train[split].isin(test[split])]
                train=supported(train,["forest","condition"])
                if train.forest.nunique()<3 or train.species.nunique()<8 or train.genus.nunique()<3:continue
                pred=[dict.fromkeys(spp,0.)]+[fit(train,test,k) for k in (0,1,3)]
                cc=[];npairs=0
                for _,g in test.groupby("condition"):
                    err=[];acc=[]
                    for a,b in combinations(g.itertuples(),2):
                        d=b.y-a.y
                        ps=np.array([p[b.species]-p[a.species] for p in pred])
                        err.append(abs(d-ps));acc.append(np.where((abs(d)<1e-10)|(abs(ps)<1e-10),.5,(ps*d>0).astype(float)))
                    npairs+=len(err)
                    cc.append([np.mean(err,axis=0),np.mean(acc,axis=0)])
                out[(method,split,forest)]={"mae":np.mean([c[0] for c in cc],axis=0),"acc":np.mean([c[1] for c in cc],axis=0),"n":npairs}
    return out
if __name__=="__main__":
    archived=json.loads((HERE/"DIGIT_TRANSFER_RESULTS_20261204.json").read_text())
    for case in archived["results"]:
        obs=scenario(case["conf"])
        expected={(r["method"],r["split"],r["forest"]):r for r in case["scores"]}
        assert obs.keys()==expected.keys(),case["conf"]
        for key in obs:
            for metric in ("mae","acc"):
                np.testing.assert_allclose(obs[key][metric],expected[key][metric],rtol=1e-7,atol=1e-8,err_msg=str(key))
            assert obs[key]["n"]==expected[key]["n"]
        print(case["conf"]["name"],len(obs),"folds reproduced")

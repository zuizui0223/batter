"""Replay the GEDI contextual digit-shape screen, from pinned repository inputs.

python replay_digit_gedi.py [gedi_absolute_profiles.zip]
Optional ZIP verifies the profile rows against the original native grid.
This is a separate Python implementation; not yet executed in a full checkout.
"""
from pathlib import Path
from itertools import combinations
from hashlib import sha256
from zipfile import ZipFile
from io import BytesIO
import argparse,json
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent
ALIAS={"artibeus_anderseni":"dermanura_anderseni","artibeus_cinereus":"dermanura_cinerea",
       "artibeus_glaucus":"dermanura_glauca","artibeus_gnomus":"dermanura_gnoma"}
def supported(f,keys):
    return f.loc[f.groupby(keys).species.transform("size")>=2].copy()
def run(F,T,K,sites,physical,conf):
    t=T.loc[T.flag.eq("ok")&T.n.ge(conf["specimens"])]
    if conf["matched"]:t=t.loc[t.index.isin(physical)]
    f=supported(F.loc[F.species.isin(t.index)&F.records.ge(conf["cutoff"])&
                      F.forest.isin(sites.index)],["method","forest","condition"])
    f["y"]=np.log((f.high+.5)/(f.low+.5));f["genus"]=f.species.str.split("_").str[0]
    traits=np.log(pd.DataFrame({"FL":t.FL,"D3":t.LD3/t.FL,"D5":t.LD5/t.FL}))
    q=np.vstack(sites.profile);q=q/q.sum(axis=1,keepdims=True)
    context=conf["context"]
    v={"profile":np.sqrt(q),"low_0_10":q[:,:2].sum(1)[:,None],
       "integral":np.log(5*np.vstack(sites.profile).sum(1))[:,None],
       "centroid":(q@(np.arange(16)*5+2.5))[:,None]}[context]
    z=pd.DataFrame(v,index=sites.index)
    out={}
    for method,rr in f.groupby("method"):
        if method!="capture":continue
        for split in ("forest","species","genus"):
            for forest,test in rr.groupby("forest"):
                train=rr.loc[rr.forest.ne(forest)]
                if split!="forest":train=train.loc[~train[split].isin(test[split])]
                train=supported(train,["forest","condition"]).reset_index(drop=True)
                tf=train.forest.nunique()
                if tf<3 or train.species.nunique()<8 or train.genus.nunique()<3:continue
                tz=z.loc[train.forest.unique()]
                if len(tz.drop_duplicates())<3:continue
                zz=z-tz.mean(axis=0)
                zz=zz/np.sqrt(np.mean(np.sum(zz.loc[tz.index].values**2,axis=1)))
                tr=traits.loc[train.species.unique()]
                x=(traits-tr.mean())/tr.std(ddof=0).replace(0,1)
                # Group-centering matrix plus square root of forest-equal weights.
                N=len(train);H=np.eye(N);w=np.zeros(N)
                for _,fr in train.groupby("forest"):
                    for _,g in fr.groupby("condition"):
                        i=g.index.to_numpy()
                        H[np.ix_(i,i)]-=1/len(i)
                        w[i]=np.sqrt(N/(tf*fr.condition.nunique()*len(i)))
                M=w[:,None]*H
                def kernels(a,b):
                    xa=x.loc[a.species].values;xb=x.loc[b.species].values
                    S=K.loc[a.species,b.species].values+np.outer(xa[:,0],xb[:,0])
                    d=xa[:,1:]@xb[:,1:].T
                    zz0=zz.loc[a.forest].values@zz.loc[b.forest].values.T
                    return [S,S+d,S+d+S*zz0,S+d+(S+d)*zz0]
                kt=kernels(train,train);ke=kernels(test,train)
                y=M@train.y.values
                preds=np.array([b@M.T@np.linalg.solve(M@a@M.T+np.eye(N),y)
                                for a,b in zip(kt,ke)]).T
                test=test.copy();test["j"]=np.arange(len(test))
                es=[];acc=[];n=0
                for _,g in test.groupby("condition"):
                    errors=[];ranks=[]
                    for a,b in combinations(g.itertuples(),2):
                        d=b.y-a.y;ps=preds[b.j]-preds[a.j]
                        errors.append(abs(d-ps))
                        ranks.append(np.where((abs(d)<1e-10)|(abs(ps)<1e-10),.5,(ps*d>0).astype(float)))
                    n+=len(errors);es.append(np.mean(errors,axis=0));acc.append(np.mean(ranks,axis=0))
                out[(method,split,forest)]=(n,np.mean(es,axis=0),np.mean(acc,axis=0))
    return out
def main(archive):
    F=pd.read_csv(HERE.parent/"field_inventory.csv")
    T=pd.read_csv(HERE/"castillo2020_table1_means.csv")
    T["species"]=T.species.replace(ALIAS);assert T.species.is_unique
    T=T.set_index("species")
    with np.load(HERE.parent/"node_ages.npz") as z:
        names=list(z["names"]);a=z["ages_ma"]
    K=pd.DataFrame((1-a/a.max(axis=(1,2),keepdims=True)).mean(axis=0)+1e-8*np.eye(len(names)),index=names,columns=names)
    F=F.loc[F.tree_match&F.forest.ne("PedrasGrandes")&F.species.isin(names)]
    w=json.loads((HERE/"JOINT_WING_TRANSFER_RESULTS_20261204.json").read_text())
    physical={r["id"] for r in w["physicalArchive"]["physicalRows"]}
    total=0
    for context in ("profile","low_0_10","integral","centroid"):
        data=json.loads((HERE/f"gedi_{context}_results.json").read_text())
        sites=pd.DataFrame(data["sites"]).set_index("forest")
        if archive:
            assert sha256(archive.read_bytes()).hexdigest()==data["gedi"]["sha256"]
            with ZipFile(archive) as z:
                assert z.testzip() is None
                b=z.read("gedi_absolute_profiles.npz")
            assert sha256(b).hexdigest()==data["gedi"]["member_sha256"]
            with np.load(BytesIO(b)) as e:
                ij={(int(r),int(c)):i for i,(r,c) in enumerate(zip(e["row"],e["col"]))}
                for r in sites.itertuples():
                    i=ij[(r.row,r.col)]
                    np.testing.assert_array_equal(e["mean_PAVD"][i],r.profile)
                    assert e["count"][i].min()==r.min_count
        for case in data["results"]:
            out=run(F,T,K,sites,physical,case["conf"])
            expected={(s["method"],s["split"],s["forest"]):s for s in case["scores"]}
            assert expected.keys()==out.keys(),case["conf"]
            for k,(n,e,a) in out.items():
                assert n==expected[k]["n"]
                np.testing.assert_allclose(e,expected[k]["mae"],atol=1e-8,rtol=0)
                np.testing.assert_allclose(a,expected[k]["acc"],atol=1e-10,rtol=0)
            total+=len(out)
            print(case["conf"]["name"],len(out),"folds reproduced")
    print("PASS",total)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("archive",type=Path,nargs="?")
    main(p.parse_args().archive)

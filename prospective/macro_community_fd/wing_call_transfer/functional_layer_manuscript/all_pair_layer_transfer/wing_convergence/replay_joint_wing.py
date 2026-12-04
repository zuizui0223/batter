"""Replay matched-panel physical vs digit-wing analysis from source files.

python replay_joint_wing.py /path/to/physical_wing_original.zip
Independent local fit using extracted field/trait rows and averaged tree kernel
matched the archived 144 aggregate MAEs to <5e-10 versus rounded JS outputs.
This full-source command is provided for reproducibility.
"""
from pathlib import Path
from itertools import combinations
from io import BytesIO
from zipfile import ZipFile
from hashlib import sha256
import argparse,json
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent

def supported(f,keys):
    return f.loc[f.groupby(keys).species.transform("size")>=2].copy()

def run(F,T,K,conf):
    t=T.loc[(T.n>=conf["specimens"]) & (conf["flagged"] | T.flag.eq("ok"))]
    f=supported(F.loc[F.species.isin(t.index)&F.records.ge(conf["cutoff"])],
                ["method","forest","condition"])
    f["y"]=np.log((f.high+.5)/(f.low+.5)); f["genus"]=f.species.str.split("_").str[0]
    spp=sorted(f.species.unique())
    L=np.linalg.cholesky(K.loc[spp,spp].values+1e-8*np.eye(len(spp)))
    traits=np.log(pd.DataFrame({"FL":t.FL,"mass":t.mass_g_physical,"AR":t.AR,
                               "WL":t.WL_N_m2,"D3":t.LD3/t.FL,"D5":t.LD5/t.FL})).loc[spp]
    size=["FL"] if conf["flOnly"] else ["FL","mass"]
    cols=[[],size,size+["AR","WL"],size+["D3","D5"],size+["AR","WL","D3","D5"]]
    index={s:i for i,s in enumerate(spp)}
    out={}; support={}
    for method,rr in f.groupby("method"):
        for split in ["forest","species","genus"]:
            for forest,test in rr.groupby("forest"):
                train=rr.loc[rr.forest.ne(forest)]
                if split!="forest":train=train.loc[~train[split].isin(test[split])]
                train=supported(train,["forest","condition"])
                tf,ts,tg=train.forest.nunique(),train.species.nunique(),train.genus.nunique()
                ok=tf>=3 and ts>=8 and tg>=3
                key=(method,split,forest)
                support[key]=(tf,ts,tg,test.species.nunique(),ok)
                if not ok:continue
                preds=[np.zeros(len(spp))]
                for c in cols:
                    tr=traits.loc[sorted(train.species.unique()),c]
                    x=np.c_[L,((traits[c]-tr.mean())/tr.std(ddof=0).replace(0,1)).values]
                    A=[];b=[]
                    for _,fr in train.groupby("forest"):
                        for _,g in fr.groupby("condition"):
                            row=x[[index[s] for s in g.species]]
                            wt=np.sqrt(len(train)/(tf*fr.condition.nunique()*len(g)))
                            A.append((row-row.mean(axis=0))*wt)
                            b.append((g.y.values-g.y.mean())*wt)
                    A=np.vstack(A);b=np.concatenate(b)
                    p=np.linalg.lstsq(np.vstack([A,np.sqrt(conf["penalty"])*np.eye(A.shape[1])]),
                                      np.r_[b,np.zeros(A.shape[1])],rcond=None)[0]
                    preds.append(x@p)
                errors=[];ranks=[];n=0
                for _,g in test.groupby("condition"):
                    e=[];a1=[]
                    for a,b in combinations(g.itertuples(),2):
                        obs=b.y-a.y
                        pr=np.array([p[index[b.species]]-p[index[a.species]] for p in preds])
                        e.append(abs(obs-pr))
                        a1.append(np.where((abs(obs)<1e-10)|(abs(pr)<1e-10),.5,(obs*pr>0).astype(float)))
                    n+=len(e);errors.append(np.mean(e,axis=0));ranks.append(np.mean(a1,axis=0))
                out[key]=(n,np.mean(errors,axis=0),np.mean(ranks,axis=0))
    return out,support

def main(archive):
    with ZipFile(archive) as z:
        assert z.testzip() is None
        raw=z.read("primary_LSA_physical.csv")
    assert sha256(raw).hexdigest()=="99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b"
    w=pd.read_csv(BytesIO(raw))
    w["species"]=w["scientificName.iucn"].str.strip().str.lower().str.replace(r"\s+","_",regex=True)
    assert len(w)==280 and w.species.is_unique
    F=pd.read_csv(HERE.parent/"field_inventory.csv")
    T=pd.read_csv(HERE/"castillo2020_table1_means.csv").set_index("species")
    T=T.join(w.set_index("species")[["AR","WL_N_m2","mass_g_physical"]],how="inner")
    with np.load(HERE.parent/"node_ages.npz") as z:
        names=list(z["names"]);age=z["ages_ma"]
    K=pd.DataFrame((1-age/age.max(axis=(1,2),keepdims=True)).mean(axis=0),index=names,columns=names)
    F=F.loc[F.tree_match&F.forest.ne("PedrasGrandes")&F.species.isin(names)]
    expected=json.loads((HERE/"JOINT_WING_TRANSFER_RESULTS_20261204.json").read_text())
    archived=pd.DataFrame(expected["physicalArchive"]["physicalRows"]).set_index("id").astype(float)
    np.testing.assert_allclose(archived,T.loc[archived.index,archived.columns],rtol=1e-12)
    total=0;maxerr=0.
    for case in expected["results"]:
        out,support=run(F,T,K,case["conf"])
        es={(r["method"],r["split"],r["forest"]):(r["tf"],r["ts"],r["tg"],r["test_species"],r["ok"]) for r in case["support"]}
        assert es==support
        old={(r["method"],r["split"],r["forest"]):r for r in case["scores"]}
        assert old.keys()==out.keys()
        for k,(n,e,a) in out.items():
            assert n==old[k]["n"]
            np.testing.assert_allclose(e,old[k]["mae"],rtol=0,atol=1e-8)
            np.testing.assert_allclose(a,old[k]["acc"],rtol=0,atol=1e-10)
            maxerr=max(maxerr,np.max(abs(e-old[k]["mae"])))
        total+=len(out)
        print(case["conf"]["name"],len(out),"folds reproduced")
    print("PASS",total,"folds; maximum MAE error",maxerr)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("archive",type=Path)
    main(p.parse_args().archive)

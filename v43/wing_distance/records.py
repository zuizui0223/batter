"""Rebuild ordered differences without using any observations from outside a panel."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
DATA = HERE.parents[1] / "v42" / "data"
KEY = ["a","b"]
EXCLUDE = ["Pinkaiti","Catuaba","Tolima","PedrasGrandes"]


def save(df, label):
    pd.DataFrame(df).to_csv(OUT/(label+".csv"), index=False, float_format="%.12g",lineterminator="\n")


def records():
    traits=pd.read_csv(HERE/"inputs/coverage.csv").dropna(subset=["v42"])
    assert traits.groupby("canonical").v42.nunique().eq(1).all()
    x=pd.read_csv(DATA/"capture.csv")
    x=x.loc[~x.forest.isin(EXCLUDE)].merge(
        traits[["taxon_key","canonical","v42","origin"]],left_on="sp",right_on="taxon_key",validate="m:1")
    flags=pd.read_csv(DATA/"pair_decisions_v09.csv").query("method=='capture' and binomial_archive_key==1 and count_total>=5")[["panel_id","taxon_key","archive_zero_unverified"]]
    x=x.merge(flags,left_on=["panel","sp"],right_on=["panel_id","taxon_key"],validate="1:1")
    x=x.rename(columns={"canonical":"name","v42":"wing","archive_zero_unverified":"flag"})
    x["n"]=x.U+x.L
    x["y"]=100*x.U/(x.U+x.r*x.L)
    assert len(x)==174 and x.n.sum()==8880 and x.name.nunique()==49
    assert not x.duplicated(["panel","name"]).any() and x.groupby("panel").r.nunique().eq(1).all()
    return x.sort_values(["panel","name"]).reset_index(drop=True)


def panels(x):
    rows=[]
    for panel,g in x.groupby("panel"):
        for u,v in combinations(g.itertuples(),2):
            assert u.name<v.name and u.forest==v.forest
            sign=np.sign(u.U*v.n-v.U*u.n)
            gap=u.y-v.y
            assert sign==np.sign(np.round(gap,10))
            rows.append((u.name,v.name,u.forest,panel,u.Index,v.Index,u.wing-v.wing,
                         min(u.n,v.n),gap,sign,max(u.flag,v.flag)))
    return pd.DataFrame(rows,columns="a b target panel i j D n gap s flag".split())


def forest(p):
    g=p.groupby(KEY+["target"])
    t=g.agg(gap=("gap","mean"),s=("s","mean"),D=("D","first"),n=("n","min"),panels=("s","size")).reset_index()
    assert (g.D.nunique()==1).all()
    return t[t.groupby(KEY).s.transform("size")>=2].reset_index(drop=True)


def stability(t):
    # Sum over distinct forests without treating those comparisons as independent.
    k=t.groupby(KEY).agg(forests=("s","size"),total=("s","sum"),squares=("s",lambda v:v@v),
                         D=("D","first")).reset_index()
    k["score"]=50+50*(k.total**2-k.squares)/(k.forests*(k.forests-1))
    k["delta"]=abs(k.D)
    k["quartile"]=pd.qcut(k.delta,4,labels=False)+1
    return k.drop(columns=["total","squares"])


def main():
    x=records()
    p=panels(x)
    t=forest(p)
    v=t[t.s!=0].copy()
    v.s=np.sign(v.s)
    v=v[v.groupby(KEY).s.transform("size")>=2]
    w=stability(v)
    ref=pd.read_csv(HERE/"inputs/v45_pairs.csv")
    assert len(w)==len(ref)==266 and len(p)==1257 and (p.s==0).sum()==70
    assert w[KEY].equals(ref[KEY])
    np.testing.assert_allclose(w.score,100*ref.stable)
    np.testing.assert_allclose(w.delta,ref.delta)
    assert w.quartile.equals(ref.quartile) or (w.quartile==ref.quartile).all()
    k=stability(t)
    assert len(k)==287 and len(t)==757
    save(k,"pairs")
    print("PASS v45 and retained-tie bridge",len(w),len(k),len(t))


if __name__=="__main__":
    main()

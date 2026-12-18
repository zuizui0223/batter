"""Pair-order retention, robustness checks and transfer to one held-out forest."""
import numpy as np
import pandas as pd
from pairs import build, collapse, save, summary, weights, high, predict, sign, DATA, MAP
from reference import simulate


def robustness(z,d):
    rows=[summary(d,"primary"),summary(d,"cut70",cut=.7),summary(d,"cut90",cut=.9),
          summary(d,"jaccard",metric="jaccard"),summary(collapse(z[z.tie==0]),"drop_ties"),
          summary(d[d.guild!="other"],"same_diet"),summary(d[d.guild=="fruit"],"fruit"),
          summary(d[d.guild=="animal"],"animal"),summary(d[d.congeneric],"congeneric"),
          summary(d[~d.congeneric],"different_genus")]
    for tag,options in [("ten_focal",dict(focal=10)),("five_other",dict(other=5)),
                        ("raw_names",dict(names=False)),("drop_legacy",dict(legacy=False)),
                        ("drop_flagged_focal",dict(verified=True))]:
        rows.append(summary(collapse(build(**options)[1]),tag))
    largest=d.link.value_counts().index[:2]
    rows.append(summary(d[~d.link.isin(largest)],"drop_two_largest_links"))
    save(rows,"sensitivity")
    deletions=[]
    for f in sorted(set(d.f)|set(d.h)):
        deletions.append(dict(unit="forest",**summary(d[(d.f!=f)&(d.h!=f)],f)))
    a=d.a.str.split("_").str[0]
    b=d.b.str.split("_").str[0]
    for g in sorted(set(a)|set(b)):
        deletions.append(dict(unit="focal_genus",**summary(d[(a!=g)&(b!=g)],g)))
    save(deletions,"deletions")


def wing(z,d):
    # Post hoc decomposition of the same pair order. No fit to the capture data.
    traits=pd.read_csv(DATA/"digits.csv").query("source_flag=='ok'").copy()
    traits["name"]=traits.sp.replace(MAP)
    assert traits.name.is_unique and "artibeus_lituratus" not in set(traits.name)
    traits=traits.set_index("name")
    wing=np.log(traits.LD3/traits.LD5)
    a=z.a.map(wing)
    b=z.b.map(wing)
    direction=sign(a-b)
    r=z.loc[np.isfinite(direction)&(direction!=0)].copy()
    r["wing_a"]=a.loc[r.index]
    r["wing_b"]=b.loc[r.index]
    sg=direction[r.index]
    g=sign(r.gap1)*sg
    h=sign(r.gap2)*sg
    r["both_match"]=100*((g>0)&(h>0))
    r["both_oppose"]=100*((g<0)&(h<0))
    r["switch"]=100*(g*h<0)
    r["any_tie"]=100*(g*h==0)
    r["wing_score"]=50+25*(g+h)
    fields=["both_match","both_oppose","switch","any_tie","wing_score"]
    t=r.groupby(["pair","link"])[["wing_a","wing_b"]+fields].mean().reset_index()
    k=d.merge(t,on=["pair","link"],validate="one_to_one")
    assert np.allclose(k[fields[:4]].sum(axis=1),100)
    assert np.allclose(k.both_match+k.both_oppose+.5*k.any_tie,k.score)
    out=[]
    for label,rows in [("all",k),("same_diet",k[k.guild!="other"]),("fruit",k[k.guild=="fruit"]),
                       ("animal",k[k.guild=="animal"]),("congeneric",k[k.congeneric])]:
        for area,group in [("all",rows),("high",rows[high(rows.bc)])]:
            if len(group)==0:
                continue
            out.append(dict(subset=label,region=area,pairs=group.pair.nunique(),links=group.link.nunique(),
                            cells=len(group),species=len(set(group.a)|set(group.b)),
                            **{n:weights(group)@group[n] for n in ["score"]+fields}))
    save(out,"wing")
    return t


def main():
    x,z=build()
    d=collapse(z)
    assert x.groupby("name").guild.nunique().eq(1).all()
    for i,j,key in [("i","j","gap1"),("k","l","gap2")]:
        diff=x.U.to_numpy()[z[i]]*x.N.to_numpy()[z[j]]-x.U.to_numpy()[z[j]]*x.N.to_numpy()[z[i]]
        np.testing.assert_equal(sign(diff),sign(z[key]))
    # Post hoc worked example. Keep every joint panel for this pair, including reversals.
    focus=["artibeus_planirostris","carollia_perspicillata"]
    ex=x[x.name.isin(focus)].copy()
    ex=ex[ex.groupby("panel").name.transform("size")==2]
    save(ex[["forest","panel","name","N","U","L","r","flag","y"]],"example")
    aux=wing(z,d)
    part=d.merge(aux,on=["pair","link"],how="left",validate="one_to_one")
    part["high"]=high(part.bc)
    save(part.drop(columns=["a","b","f","h"]),"contrasts")
    m=part.groupby(["pair","high"]).score.agg(["mean","size"]).unstack()
    m.columns=["low","high","n_low","n_high"]
    m=m.dropna().copy()
    m["change"]=m.high-m.low
    save(m.reset_index(),"matched")
    robustness(z,d)
    folds,stats=predict(z,d)
    save(folds,"forecasts")
    save(stats,"prediction")
    save(folds.groupby("target").agg(rows=("pair","size"),**{k:(k,"mean") for k in stats.model}).reset_index(),"forest")
    simulate(x,z,d)
    print("PASS",len(z),"panel comparisons,",len(d),"cells,",len(m),"pairs on both sides,",len(folds),"tests")

if __name__=="__main__":
    main()

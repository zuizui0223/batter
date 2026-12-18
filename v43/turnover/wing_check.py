"""Exploratory wing diagnostics. Keep species as the permutation units."""
from itertools import permutations,product
import numpy as np
import pandas as pd
from pairs import OUT, inputs, save, sign, weights
from reference import B,SEED


def permute(t,guild,within):
    # Pair means have one vote each. All occurrences of a species share one wing value.
    q=t.groupby("pair").agg({"wing_a":"first","wing_b":"first","wing_score":"mean","score":"mean"})
    left,right=zip(*(s.split(" / ") for s in q.index))
    wing={**dict(zip(left,q.wing_a)),**dict(zip(right,q.wing_b))}
    names=sorted(wing)
    w=np.array([wing[s] for s in names])
    assert len(w)==len(set(w))
    i,j=[np.array([names.index(s) for s in sp]) for sp in (left,right)]
    if within:
        a,b=[[k for k,s in enumerate(names) if guild[s]==g] for g in ("fruit","animal")]
        assert len(a)+len(b)==len(names) and len(a)==7 and len(b)==3
        pool=np.array([list(f)+list(m) for f,m in product(permutations(w[a]),permutations(w[b]))])
        draws=pool[:,np.argsort(a+b)]
    else:
        draws=np.random.default_rng(SEED+2).permuted(np.tile(w,(B,1)),axis=1)
    orientation=sign(w[i]-w[j])
    # Reversing the wing order reverses each score about 50. Ties stay at 50.
    delta=(q.wing_score.to_numpy()-50)*orientation
    sims=50+sign(draws[:,i]-draws[:,j])@delta/len(q)
    value=q.wing_score.mean()
    extra=int(not within)
    p=((sims>=value-1e-8).sum()+extra)/(len(sims)+extra)
    return dict(subset="within_guild" if within else "all",pairs=len(q),species=len(names),
                observed=value,draws=len(sims),exact=int(within),expected=sims.mean(),
                q025=np.quantile(sims,.025),q975=np.quantile(sims,.975),upper=p)


def deletion(t):
    def row(kind,name,a):
        return dict(unit=kind,removed=name,pairs=a.pair.nunique(),rows=len(a),
                    **{k:weights(a)@a[k] for k in ["wing_score","score","both_match","both_oppose"]})
    out=[]
    for f in sorted(set(t.link.str.split(" / ").explode())):
        out.append(row("forest",f,t[~t.link.str.split(" / ").map(lambda s:f in s)]))
    for s in sorted(set(t.pair.str.split(" / ").explode())):
        out.append(row("focal_species",s,t[~t.pair.str.split(" / ").map(lambda pair:s in pair)]))
    return out


def forecast(t):
    # Match on exactly the same evaluated pair-by-forest rows.
    f=pd.read_csv(OUT/"forecasts.csv")
    q=t.drop_duplicates("pair")[["pair","wing_a","wing_b"]]
    z=f.merge(q,on="pair",validate="many_to_one")
    z["wing"]=50+50*sign(z.wing_a-z.wing_b)*z.mean_sign
    out=[]
    for group,folds in [("all",z),("at_least_one_high",z[z.max_bc>=.8-1e-12]),
                        ("all_donors_high",z[z.min_bc>=.8-1e-12])]:
        for column in ["history","similarity","wing"]:
            out.append(dict(subset=group,model=column,pairs=folds.pair.nunique(),forests=folds.target.nunique(),
                            rows=len(folds),pair_mean=weights(folds)@folds[column],
                            forest_mean=weights(folds,"target")@folds[column]))
    return out


if __name__=="__main__":
    t=pd.read_csv(OUT/"contrasts.csv").dropna(subset=["wing_a","wing_b"])
    big=t[t.high]
    x,_=inputs()
    guild=dict(zip(x.name,x.guild))
    save([permute(big,guild,False),permute(big[big.guild!="other"],guild,True)],"wing_reference")
    save(deletion(big),"wing_deletions")
    save(forecast(t),"wing_forecast")

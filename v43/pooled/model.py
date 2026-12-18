"""Construct same-panel predictors and hold out a whole forest at once."""
from pathlib import Path
from dataclasses import dataclass
from itertools import combinations

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / "v42" / "data"
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)


def write(df, name):
    pd.DataFrame(df).to_csv(OUT / (name + ".csv"), index=False, float_format="%.12g", lineterminator="\n")


def load():
    x = pd.read_csv(DATA/"capture.csv").query("use").copy()
    a = pd.read_csv(DATA/"pair_decisions_v09.csv")
    a = a[a.panel_id.isin(x.panel)].query(
        "method=='capture' and paired_counts_known==1 and binomial_archive_key==1 "
        "and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 "
        "and count_total>=1").copy()
    assert len(a)==415 and a.count_total.sum()==9350
    b = a[a.count_total>=5].set_index(["panel_id","taxon_key"]).sort_index()
    x = x.set_index(["panel","sp"]).sort_index()
    assert list(b.index)==list(x.index) and len(b)==238
    np.testing.assert_allclose(b[["upper_count","lower_count","effort_ratio"]],x[["U","L","r"]])
    x = x.reset_index()
    x["y"] = 100*x.U/(x.U+x.r*x.L)
    x["N"] = x.U+x.L
    x["flag"] = b.archive_zero_unverified.to_numpy()
    loc = pd.concat([pd.read_csv(DATA/f"locations_{s}.csv") for s in ("archive","supplement")])
    lat,lon=np.radians(loc[["lat","lon"]].to_numpy().T)
    h = np.sin((lat[:,None]-lat)/2)**2+np.cos(lat[:,None])*np.cos(lat)*np.sin((lon[:,None]-lon)/2)**2
    km = pd.DataFrame(12742*np.arcsin(np.sqrt(h)),index=loc.landscape_id,columns=loc.landscape_id)
    assert km.index.is_unique and set(km.index)==set(x.forest)
    mapping = {"artibeus_watsoni":"dermanura_watsoni"}
    for r in pd.read_csv(HERE/"links.csv").itertuples():
        mapping[r.key]=mapping[r.source]=r.accepted
    return x,a,km,mapping


X,RAW,KM,MAP = load()
LEGACY=set(RAW.loc[RAW.historical_name_collision.eq(1),"taxon_key"])


@dataclass
class Block:
    name: str
    sites: np.ndarray
    response: np.ndarray
    design: np.ndarray
    labels: np.ndarray
    congeneric: np.ndarray
    env: np.ndarray
    km: np.ndarray
    panels: list
    counts: np.ndarray
    any_panel: np.ndarray

    @property
    def genus(self):
        return self.name.split("_")[0]

    def features(self, kind="identity"):
        if kind=="any":
            # Average of the within-panel 'any' flags, not an OR across forests.
            return self.any_panel
        if kind=="richness":
            return self.design[:,self.congeneric].sum(axis=1,keepdims=True)
        return self.design[:,self.congeneric]


def dataset(partner_min=1, focal_min=5, n_min=3, harmonize=True, allow_legacy=False,
            drop_zero=False, omit=None, exclude=None):
    conv=MAP if harmonize else {}
    x=X[(X.forest!=omit)&(X.N>=focal_min)].copy()
    if drop_zero:
        x=x[x.flag==0]
    x["name"]=x.sp.replace(conv)
    assert not x.duplicated(["name","panel"]).any()
    a=RAW[RAW.count_total>=partner_min].copy()
    if not allow_legacy:
        a=a[~a.taxon_key.isin(LEGACY)]
    a["name"]=a.taxon_key.replace(conv)
    binary=pd.crosstab(a.panel_id,a.name).gt(0).astype(float)
    binary=binary.reindex(sorted(X.panel.unique()),fill_value=0.)
    totals=RAW.groupby("panel_id").count_total.sum()
    blocks=[]
    for sp,g in x.groupby("name"):
        genus=sp.split("_")[0]
        if g.forest.nunique()<n_min or genus==exclude:
            continue
        kept=binary.columns[binary.columns!=sp]
        is_con=np.array([name.split("_")[0]==genus for name in kept])
        forests,observed,design,env,panels,counts,any_panel=[],[],[],[],[],[],[]
        for f,t in g.groupby("forest"):
            pp=t.panel.tolist()
            z=binary.loc[pp,kept].to_numpy()
            forests.append(f)
            observed.append(t.y.mean())
            design.append(z.mean(axis=0))
            any_panel.append(z[:,is_con].any(axis=1).mean())
            panels.append(tuple(pp))
            counts.append(int(t.N.sum()))
            env.append([np.log(t.r).mean(),
                        np.log10(1+totals.loc[pp].to_numpy()-t.N.to_numpy()).mean()])
        dist=KM.loc[forests,forests].to_numpy()
        block=Block(sp,np.array(forests),np.array(observed),np.array(design),
                    np.array(kept),is_con,np.array(env),dist,panels,np.array(counts),np.array(any_panel)[:,None])
        blocks.append(block)
    return blocks


def weights(K,i,tr,penalty):
    """Return the linear prediction weights of kernel ridge with a free intercept."""
    k=len(tr)
    if k==1 or np.isinf(penalty):
        return np.full(k,1/k)
    # Solve the augmented normal equations. The last row enforces sum w = 1.
    A=np.ones((k+1,k+1))
    A[:k,:k]=K[np.ix_(tr,tr)]+penalty*np.eye(k)
    A[k,k]=0
    w=np.linalg.solve(A,np.r_[K[tr,i],1.])[:k]
    assert abs(w.sum()-1)<1e-9
    return w


def predict(blocks,penalty=2.,kind="identity",background=False,buffer=0.,omit=None,
            include_inner=False,details=False):
    records=[]
    for b in blocks:
        F=b.features(kind)
        back=np.zeros_like(b.km)
        if background:
            back=np.exp(-b.km/1500)+b.env@b.env.T
        K=back+F@F.T
        keep=b.sites!=omit
        if keep.sum()<2 or (not include_inner and keep.sum()<3):
            continue
        for i in np.flatnonzero(keep):
            tr=np.flatnonzero(keep & (b.km[i]>=buffer) & (b.sites!=b.sites[i]))
            if len(tr)<(1 if include_inner else 2):
                continue
            assert i not in tr and (omit is None or omit not in b.sites[tr])
            y=b.response[tr]
            ref=weights(back,i,tr,2.)@y if background else y.mean()
            # For the background comparison penalty is always 2 for both models.
            w=weights(K,i,tr,penalty)
            estimate=w@y
            varying=np.ptp(F[tr],axis=0)>0
            row=dict(species=b.name,genus=b.genus,forest=b.sites[i],n_train=len(tr),
                     observed=b.response[i],base=np.clip(ref,0,100),pred=np.clip(estimate,0,100),
                     active=int(varying.sum()),any_record=int(b.any_panel[i,0]>0),
                     n_captures=b.counts[i],n_panels=len(b.panels[i]),clipped=int(estimate<0 or estimate>100))
            if details:
                assert kind=="identity"
                names=b.labels[b.congeneric]
                row.update(partners="|".join(names[F[i]>0]), varying_names="|".join(names[varying]),
                           train="|".join(b.sites[tr]), min_km=b.km[i,tr].min(),
                           weight_min=w.min(), weight_max=w.max())
            records.append(row)
    df=pd.DataFrame(records)
    assert not df.duplicated(["species","forest"]).any()
    return df


def errors(pred):
    p=pred.copy()
    for key in ["base","pred"]:
        e=p[key]-p.observed
        p["mae_"+key]=abs(e)
        p["mse_"+key]=e**2
    p["change"]=p.mae_pred-p.mae_base
    return p


def summarize(pred,tag,unit="forest"):
    df=errors(pred)
    metrics=["mae_base","mae_pred","mse_base","mse_pred","change"]
    by=df.groupby(unit)[metrics].mean()
    m=by.mean()
    return dict(scenario=tag,unit=unit,sites=df.forest.nunique(),species=df.species.nunique(),
                genera=df.genus.nunique(),rows=len(df),active_rows=int((df.active>0).sum()),
                improved=int((by.change< -1e-9).sum()),worse=int((by.change>1e-9).sum()),
                equal=int((abs(by.change)<=1e-9).sum()),clipped=int(df.clipped.sum()),
                **m.to_dict(),mse_gain_pct=100*(1-m.mse_pred/m.mse_base))


def nested(blocks):
    # Inner loss uses only forests other than the outer target. Every retained species
    # has >=2 training forests when entering inner validation. Constant fits for n=1.
    selected=[]
    out=[]
    grid=[np.inf,16.,4.,2.,1.,.5]
    for f in sorted({f for b in blocks for f in b.sites}):
        scores=[]
        for lam in grid:
            inner=predict(blocks,penalty=lam,omit=f,include_inner=True)
            assert f not in set(inner.forest)
            score=summarize(inner,"inner")["mae_pred"]
            scores.append(score)
        best=grid[np.argmin(np.round(scores,10))]
        for lam,score in zip(grid,scores):
            selected.append(dict(heldout=f,penalty=lam,inner_mae=score,chosen=lam==best))
        target=predict(blocks,penalty=best)
        out.append(target[target.forest==f].assign(penalty=best))
    return pd.concat(out,ignore_index=True),pd.DataFrame(selected)


def rank_pairs(blocks,pred):
    # Compare only species sampled in the same panel. Each prediction is out of forest.
    by={}
    for b in blocks:
        for f,panels in zip(b.sites,b.panels):
            for p in panels:
                by.setdefault((f,p),[]).append(b.name)
    y=X.assign(name=X.sp.replace(MAP)).set_index(["name","panel"]).y
    est=pred.set_index(["species","forest"])
    out=[]
    def signed(x):
        return int(np.sign(x)) if abs(x)>1e-9 else 0
    for (f,p),names in sorted(by.items()):
        for a,c in combinations(sorted(names),2):
            direction=signed(y[a,p]-y[c,p])
            if direction==0:
                continue
            r=dict(forest=f,panel=p,a=a,b=c,congeneric=a.split("_")[0]==c.split("_")[0])
            for key in ["base","pred"]:
                s=signed(est.at[(a,f),key]-est.at[(c,f),key])
                r[key]=(1+direction*s)/2
            out.append(r)
    df=pd.DataFrame(out)
    scores=[]
    for label,h in [("all",df),("congeneric",df[df.congeneric]),("other",df[~df.congeneric])]:
        m=h.groupby(["forest","panel"])[["base","pred"]].mean().groupby(level=0).mean().mean()
        scores.append(dict(group=label,forests=h.forest.nunique(),panels=h.panel.nunique(),n=len(h),
                           pairs=len(h[["a","b"]].drop_duplicates()),baseline_pct=m.base*100,
                           adjusted_pct=m.pred*100,delta_pp=100*(m.pred-m.base)))
    return df,scores

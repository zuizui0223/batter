"""Build the original discordant cases and rebuild from scratch with blocked forests."""
from collections import defaultdict
from itertools import combinations,product
from pathlib import Path
import base64,hashlib,io,json,sqlite3,sys,zipfile
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
OUT.mkdir(exist_ok=True)
PRE=HERE.parent/"wing_distance"
sys.path.insert(0,str(PRE))
from records import records,panels,DATA,KEY

def save(d,label):
    pd.DataFrame(d).to_csv(OUT/(label+".csv"),index=False,float_format="%.12g",lineterminator="\n")

def environment():
    archive=HERE.parents[1]/"prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64"
    buf=base64.b64decode(archive.read_bytes())
    assert hashlib.sha256(buf).hexdigest()=="41092c1894087935411b2d6e588acee608687cc80ae92c0ee10358c5f3938bd2"
    with zipfile.ZipFile(io.BytesIO(buf)) as z:
        db=sqlite3.connect(":memory:")
        db.deserialize(z.read("BatVerticalDB_v0.9_design.sqlite"))
        env=pd.read_sql_query("SELECT * FROM forest_environment_sources",db)
        db.close()
    g=env.query("source=='gedi'").set_index("landscape_id")
    c=env.query("source=='forest'").set_index("landscape_id").canopy_m
    pr=np.array(g.pavd_profile.map(json.loads).tolist())
    assert pr.shape==(11,16) and np.all(pr>=0)
    pr=pr/pr.sum(axis=1,keepdims=True)
    g["centroid"]=pr@np.arange(2.5,80,5)
    g["low"]=pr[:,:2].sum(axis=1)
    g["middle"]=pr[:,2:4].sum(axis=1)-.5*(pr[:,:2].sum(axis=1)+pr[:,4:6].sum(axis=1))
    loc=pd.concat([pd.read_csv(DATA/("locations_"+k+".csv")) for k in ["archive","supplement"]])
    loc=loc.set_index("landscape_id")
    assert loc.index.is_unique
    lat,lon=np.radians(loc[["lat","lon"]].to_numpy().T)
    h=np.sin((lat[:,None]-lat)/2)**2+np.cos(lat[:,None])*np.cos(lat)*np.sin((lon[:,None]-lon)/2)**2
    km=pd.DataFrame(12742*np.arcsin(np.sqrt(h)),index=loc.index,columns=loc.index)
    cum=pr.cumsum(axis=1)*5
    W=pd.DataFrame(abs(cum[:,None]-cum[None,:]).sum(axis=2),index=g.index,columns=g.index)
    return km,W,g[["centroid","low","middle"]].join(c.rename("canopy"),how="outer")


def background(x):
    tab=pd.read_csv(DATA/"pair_decisions_v09.csv")
    tab=tab[tab.panel_id.isin(x.panel)].query(
        "method=='capture' and binomial_archive_key==1 and paired_counts_known==1 and "
        "effort_ratio>0 and effort_ratio_consistent==1 and absolute_effort_ratio_conflict==0 and count_total>=1").copy()
    u=pd.read_csv(PRE/"inputs/coverage.csv").set_index("taxon_key").canonical.to_dict()
    tab["name"]=tab.taxon_key.replace(u)
    assert not tab.duplicated(["panel_id","name"]).any()
    return tab.pivot(index="panel_id",columns="name",values="count_total").fillna(0)


def prepare():
    x=records()
    p=panels(x)
    u=pd.read_csv(HERE/"inputs/guild.csv").drop_duplicates("sp").set_index("sp")
    tre=np.load(io.BytesIO(base64.b64decode((HERE/"inputs/tree.b64").read_bytes())))
    ix=pd.Index(tre["names"])
    age=np.zeros((len(ix),len(ix)))
    i,j=np.triu_indices(len(ix),1)
    age[i,j]=age[j,i]=tre["v"][tre["code"]].mean(0)
    phy=pd.DataFrame(age,index=ix,columns=ix)
    fruit=pd.read_csv(HERE/"inputs/food.csv").set_index("sp").score.to_dict()
    km,W,env=environment()
    bg=background(x)
    individuals=x.groupby(["name","forest"]).y.mean().to_dict()
    n=x.n.to_numpy()
    p["risk"]=1/n[p.i]+1/n[p.j]
    r=x.r.to_numpy()
    all_pairs=[]
    for (a,b),z in p.groupby(KEY):
        if z.target.nunique()<2:
            continue
        w=z.D.iloc[0]
        pos,neg=(a,b) if w>0 else (b,a)
        species=[pos,neg]
        food=fruit.get(pos,np.nan)-fruit.get(neg,np.nan)
        guild=u.detail.reindex(species)
        cls=float(guild.nunique()==1) if guild.notna().all() else np.nan
        diet=u.reindex(species)[["fruit","invert","nectar"]].to_numpy()
        diet=np.column_stack([diet,1-diet.sum(1)])
        ext={s:{f:y for (k,f),y in individuals.items() if k==s and f not in set(z.target)} for s in species}
        age=phy.at[u.at[a,"tree"],u.at[b,"tree"]]
        info=dict(age=age,a=a,b=b,larger=pos,smaller=neg,wing=abs(w)/.1,
                  same_guild=cls,fruit_pair=float(guild.eq("fruit").all()),
                  genus=float(a.split("_")[0]==b.split("_")[0]),
                  diet_distance=abs(diet[0]-diet[1]).sum()/2,resource=food)
        sites={}
        for f,q in z.groupby("target"):
            qbg=bg.loc[q.panel].copy()
            qbg[species]=0
            assert (qbg.sum(axis=1)>0).all()
            rel=qbg.to_numpy()/qbg.sum(axis=1).to_numpy()[:,None]
            sites[f]=dict(gap=np.sign(w)*q.gap.mean(),s=np.sign(w)*q.s.mean(),risk=q.risk.sum()/len(q)**2,
                          n=int(q.n.min()),flag=int(q.flag.max()),r=np.log(r[q.i]),rel=rel)
        attrs={}
        for f,h in combinations(sites,2):
            q,v=sites[f],sites[h]
            bc=abs(q["rel"][:,None]-v["rel"][None,:]).sum(axis=2).mean()/2
            e=abs(q["r"][:,None]-v["r"][None,:]).mean()
            water=W.at[f,h] if f in W.index and h in W.index else np.nan
            D=(env.loc[f]-env.loc[h]) if f in env.index and h in env.index else pd.Series(np.nan,index=env.columns)
            d=dict(km=km.at[f,h],distance=np.log1p(km.at[f,h]),effort=e,bc=bc,profile=water,
                   canopy=abs(D.canopy),center=abs(D.centroid))
            signed=dict(mid_change=D.middle,low_change=D.low,center_change=D.centroid)
            attrs[f,h]=dict(**d,**signed)
            attrs[h,f]=dict(**d,**{k:-v for k,v in signed.items()})
        all_pairs.append((info,sites,attrs,ext))
    assert len(all_pairs)==287
    return all_pairs


def extra(info,ext,blocked):
    y=[[v for f,v in ext[k].items() if f not in blocked] for k in [info["larger"],info["smaller"]]]
    return dict(extra_large=len(y[0]),extra_small=len(y[1]),
                extra_gap=np.mean(y[0])-np.mean(y[1]) if min(map(len,y)) else np.nan)


def case(info,sites,attrs,f,donor,other):
    h=np.mean([sites[g]["gap"] for g in donor])
    if h>=-25e-12:
        return None
    obs=sites[f]
    score=50*(1+obs["s"])
    y="reverse" if score>50 else "retain" if score<50 else "tie"
    nr=sum(sites[g]["risk"] for g in donor)/len(donor)**2
    diffs={k:np.mean([attrs[f,g][k] for g in donor]) for k in attrs[f,donor[0]]}
    return dict(**info,target=f,donors="|".join(donor),n_donors=len(donor),weight=1/(len(donor)+1),
                history=-h/10,gap=obs["gap"],outcome=y,score=score,
                donor_precision=-np.log2(nr),target_precision=-np.log2(obs["risk"]),
                donor_n=min(sites[g]["n"] for g in donor),target_n=obs["n"],
                flag=max(sites[g]["flag"] for g in [f]+donor),**other,**diffs)


def table(pool,exclude=()):
    rows=[]
    for info,sites,attrs,ext in pool:
        names=sorted(set(sites)-set(exclude))
        if len(names)<2:
            continue
        other=extra(info,ext,exclude)
        for f in names:
            row=case(info,sites,attrs,f,[g for g in names if g!=f],other)
            if row is not None:
                rows.append(row)
    return pd.DataFrame(rows)


def shared_history(pool):
    # Hold two targets out of one and the same set of history forests.
    rows=[]
    for info,sites,attrs,ext in pool:
        if len(sites)<3:
            continue
        for f,h in combinations(sorted(sites),2):
            donors=sorted(set(sites)-{f,h})
            r,t=[case(info,sites,attrs,q,donors,{}) for q in (f,h)]
            if r is None:
                assert t is None
                continue
            assert t is not None and r["history"]==t["history"]
            row={k:r[k] for k in ["a","b","donors","history","wing"]}
            row.update(f=f,h=h,yf=r["score"],yh=t["score"],first=r["outcome"],second=t["outcome"])
            for name in ["km","effort","bc","profile","center_change","mid_change","target_precision","canopy"]:
                row[name+"_diff"]=r[name]-t[name]
            rows.append(row)
    return pd.DataFrame(rows)


if __name__=="__main__":
    pool=prepare()
    z=table(pool)
    v=pd.read_csv(PRE/"results/forecasts.csv").query("directions=='opposed'").reset_index(drop=True)
    assert z[KEY+["target"]].equals(v[KEY+["target"]])
    np.testing.assert_allclose(z.history,abs(v.X)*2.5)
    np.testing.assert_allclose(z.wing,abs(v.W))
    np.testing.assert_allclose(z.score,v.score_wing)
    save(z,"cases")
    save(shared_history(pool),"shared_history")
    print(z.outcome.value_counts(),z.count(),sep="\n")

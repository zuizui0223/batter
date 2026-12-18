"""Independently verify profile, divergence age and guild predictions from raw inputs.

All discordance selection and feature construction is repeated after
removing each held forest. Use raw (unscaled) predictors with equivalent
diagonal penalties, SciPy's MINPACK solver and 1-D Wasserstein distances.
"""
import base64
from collections import defaultdict, Counter
import csv
from fractions import Fraction as F
from hashlib import sha256
from io import BytesIO
from itertools import combinations
import json
from pathlib import Path
import sqlite3
from statistics import mean
import sys
from zipfile import ZipFile

import numpy as np
from scipy.optimize import root
from scipy.special import expit
from scipy.stats import wasserstein_distance


def csvrows(path):
    with path.open(newline="",encoding="utf-8") as f:
        yield from csv.DictReader(f)


def rebuild(here):
    alias,ratio,guild,tree={},{},{},{}
    for row in csvrows(here.parent/"wing_distance/inputs/coverage.csv"):
        if row["v42"]:
            s=alias[row["taxon_key"]]=row["canonical"]
            assert ratio.setdefault(s,F(row["v42"]))==F(row["v42"])
    for row in csvrows(here/"inputs/guild.csv"):
        guild.setdefault(row["sp"],row["detail"])
        tree.setdefault(row["sp"],row["tree"])
    # Decode triangular 20-tree columns as lexicographic combinations of ordered tips.
    with np.load(BytesIO(base64.b64decode((here/"inputs/tree.b64").read_bytes()))) as z:
        tips=z["names"].tolist()
        values,codes=z["v"],z["code"]
    assert len(set(tips))==len(tips) and codes.shape==(20,len(tips)*(len(tips)-1)//2)
    ages={frozenset(pair):mean(values[col].tolist())
          for pair,col in zip(combinations(tips,2),codes.T,strict=True)}
    ages.update({frozenset([tip]):0. for tip in tips})
    src=here.parents[1]/"prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64"
    payload=base64.b64decode(src.read_bytes())
    assert sha256(payload).hexdigest()=="41092c1894087935411b2d6e588acee608687cc80ae92c0ee10358c5f3938bd2"
    panels=defaultdict(dict)
    with ZipFile(BytesIO(payload)) as z:
        con=sqlite3.connect(":memory:")
        con.deserialize(z.read("BatVerticalDB_v0.9_design.sqlite"))
        query="SELECT landscape_id,pavd_profile FROM forest_environment_sources WHERE source='gedi'"
        profiles={f:json.loads(s) for f,s in con.execute(query)}
        con.close()
        assert len(profiles)==11 and all(len(v)==16 for v in profiles.values())
        centers=np.arange(16)*5+2.5
        dist={frozenset((f,g)):wasserstein_distance(centers,centers,profiles[f],profiles[g])
              for f,g in combinations(profiles,2)}
        for row in csv.DictReader(z.read("pair_decisions_v09.csv").decode().splitlines()):
            name=alias.get(row["taxon_key"])
            site=row["landscape_id"]
            if not name or site in {"Catuaba","Tolima","Pinkaiti","PedrasGrandes"}:
                continue
            if row["method"]!="capture" or row["absolute_effort_ratio_conflict"]!="0":
                continue
            if not all(row[k]=="1" for k in ["paired_counts_known","binomial_archive_key","effort_ratio_consistent"]):
                continue
            u,l,e=map(F,(row["upper_count"],row["lower_count"],row["effort_ratio"]))
            if u+l>=5 and e>0:
                d=panels[site,row["panel_id"]]
                assert name not in d and u+l==F(row["count_total"])
                d[name]=100*u/(u+e*l)
    obs=defaultdict(lambda:defaultdict(list))
    for (site,panel),values in panels.items():
        for a,b in combinations(sorted(values),2):
            obs[a,b][site].append(values[a]-values[b])
    return obs,ratio,guild,dist,tree,ages


def cases(obs,ratio,guild,dist,tree,ages,exclude=None):
    out={}
    for (a,b),sites in obs.items():
        keep=set(sites)-{exclude}
        if len(keep)<2:
            continue
        w=ratio[a]-ratio[b]
        for target in sorted(keep):
            donor=keep-{target}
            assert exclude not in donor and exclude!=target
            diff=mean(mean(sites[h]) for h in donor)
            if w*diff>=0:
                continue
            v=[u*w for u in sites[target]]
            y=mean([F(int(q>0))+F(int(q==0),2) for q in v])
            g=float(guild[a]!=guild[b]) if guild.get(a) and guild.get(b) else np.nan
            d=mean(dist.get(frozenset((target,h)),np.nan) for h in sorted(donor))
            age=ages[frozenset((tree[a],tree[b]))]
            out[a,b,target]=dict(age=age,history=float(abs(diff)/10),wing=float(abs(w)*10),weight=1/len(keep),
                                 y=float(y),guild=g,profile=d,donors=sorted(donor))
    return out


def fit(train,test,features):
    x=np.asarray([[1.]+[r[f] for f in features] for r in train])
    y=np.array([r["y"] for r in train])
    wt=np.array([r["weight"] for r in train])
    center=wt@x/wt.sum()
    penalty=wt@(x-center)**2/wt.sum()
    penalty[0]=0.
    def score(beta):
        return x.T@(wt*(expit(x@beta)-y))+penalty*beta
    def jac(beta):
        p=expit(x@beta)
        return (x.T*(wt*p*(1-p)))@x+np.diag(penalty)
    ans=root(score,np.zeros(len(features)+1),jac=jac,method="hybr",tol=1e-11)
    assert np.max(np.abs(score(ans.x)))<1e-8
    return expit(np.dot(ans.x,[1.]+[test[f] for f in features]))


BASE=["history","wing"]
MODELS={"profile":(BASE,BASE+["profile"]),
        "guild":(BASE,BASE+["guild"]),
        "age":(BASE,BASE+["age"]),
        "age_profile":(BASE+["age"],BASE+["age","profile"]),
        "age_guild":(BASE+["age"],BASE+["age","guild"]),
        "full_vs_basic":(BASE,BASE+["age","guild","profile"])}


def verify(here):
    inputs=rebuild(here)
    full=cases(*inputs)
    assert len(full)==162
    for r in csvrows(here/"results/cases.csv"):
        v=full[r["a"],r["b"],r["target"]]
        assert sorted(r["donors"].split("|"))==v["donors"]
        for k in ("wing","weight","history","profile","age"):
            np.testing.assert_allclose(float(r[k] or "nan"),v[k],atol=1e-9,equal_nan=True)
        assert abs(float(r["score"])-v["y"]*100)<1e-8
        np.testing.assert_allclose(1-float(r["same_guild"] or "nan"),v["guild"],equal_nan=True)
    train={s:cases(*inputs,exclude=s) for s in set(k[2] for k in full)}
    found=set()
    errors=[]
    bymodel=defaultdict(list)
    for r in csvrows(here/"results/probabilities.csv"):
        m,block=r["model"],r["block"]
        if m not in MODELS or block not in {"forest","forest_species"}:
            continue
        a,b,f=r["a"],r["b"],r["target"]
        key=(a,b,f,m,block)
        assert key not in found
        found.add(key)
        test=full[a,b,f]
        rows=[d for (u,v,s),d in train[f].items() if all(np.isfinite(d[ftr]) for ftr in MODELS[m][1])
              and (block=="forest" or not {u,v}.intersection({a,b}))]
        assert len(rows)==int(r["n_train"])
        p0,p=[fit(rows,test,t) for t in MODELS[m]]
        y=test["y"]
        def loss(q):
            return y*(1-q)**2+(1-y)*q**2
        gain=loss(p0)-loss(p)
        errors.append(max(abs(float(r[k])-val) for k,val in (("baseline_p",p0),("p",p),("gain",gain))))
        bymodel[m,block].append((f,test["weight"],loss(p0),loss(p),gain))
    expected={(a,b,f,m,block) for (a,b,f),r in full.items() for m in MODELS
              if all(np.isfinite(r[ftr]) for ftr in MODELS[m][1]) for block in ("forest","forest_species")}
    assert expected==found and max(errors)<1e-7
    grouped=0
    for r in csvrows(here/"results/cv.csv"):
        k=r["model"],r["block"]
        if k not in bymodel:
            continue
        rows=bymodel[k]
        counts=Counter(v[0] for v in rows)
        weights=[w if r["weighting"]=="original" else 1/counts[s] for s,w,*_ in rows]
        for i,field in enumerate(("baseline_loss","loss","gain")):
            value=np.average([v[i+2] for v in rows],weights=weights)
            assert abs(value-float(r[field]))<1e-7
        assert len(rows)==int(r["rows"]) and len(counts)==int(r["targets"])
        grouped+=1
    assert grouped==4*len(MODELS)
    print("PASS independent guild/age/profile folds, rows",len(found),"max probability or gain error",max(errors))


if __name__=="__main__":
    verify(Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parent)

"""Species-matched geographic incidence and held-forest vertical comparisons."""
from argparse import ArgumentParser
from functools import lru_cache
from hashlib import sha256
from io import BytesIO
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile
import json
import subprocess
import sys
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import requests
from scipy.linalg import block_diag, cho_factor, cho_solve, helmert
from scipy.stats import norm
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIELD = ROOT/"prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer"
sys.path.insert(0,str(FIELD))
from analysis import counted, fit, table_gains

FOCAL = "nyctalus_lasiopterus"
DOC_HASH = "55fed8f42f9c7a5bb0985973b14eddbf2ce98482abf914abc239975d023adbae"
RECEIPT = "prospective/macro_community_fd/V33F_GUILD_LINEAGE_RESULT.json"
COMMIT = "37db295e0940108dbf5f8c678024cfb11e7efa95"
GUILDS = {"OA","EA","ET","NG","NF"}
REGIONS = {**dict.fromkeys(["Aargau","Apennines","Bavarian","Belarus_E1","Thayatal"],"Europe"),
           **dict.fromkeys(["Greensboro","Dzibilchaltun"],"North_America"),
           **dict.fromkeys(["Palanan","Makiling"],"Asia_Pacific"),
           **dict.fromkeys(["Amana","BDFFP","Caparu","Catuaba","Guacharacal","Madre_Selva","Mocoa",
                            "Paracou","Paranapiacaba","PedrasGrandes","Pinkaiti","RioDoce",
                            "Rio_Itaya","SaltoMorato","Nouragues"],"South_America")}


def save(frame,name):
    frame.to_csv(HERE/name,index=False,float_format="%.10g",lineterminator="\n")


def guild_table(cache):
    cache.mkdir(parents=True,exist_ok=True)
    path = cache/"jung_guilds_12702617.docx"
    if not path.exists():
        response = requests.get("https://ndownloader.figshare.com/files/12702617",timeout=40)
        response.raise_for_status()
        assert sha256(response.content).hexdigest()==DOC_HASH
        path.write_bytes(response.content)
    raw = path.read_bytes()
    assert sha256(raw).hexdigest()==DOC_HASH
    ns = {"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    with ZipFile(BytesIO(raw)) as z:
        table = ET.fromstring(z.read("word/document.xml")).find(".//w:tbl",ns)
    rows = [["".join(t.text or "" for t in cell.findall(".//w:t",ns)).strip()
             for cell in tr.findall("w:tc",ns)] for tr in table.findall("w:tr",ns)]
    assert rows[0][:4]==["Genus","species","Dataset","Guild"]
    g=pd.DataFrame(rows[1:],columns=rows[0])
    g["family"]=g.Genus.where(g.Genus.str.fullmatch("[A-Z]+IDAE")).ffill().str.lower()
    g=g[g.Genus.str.fullmatch("[A-Z][a-z]+")&g.species.str.fullmatch("[a-z][a-z-]+")].copy()
    g["name"]=(g.Genus+"_"+g.species).str.lower()
    return g


def inputs(cache):
    g=guild_table(cache)
    assert g.groupby("name").Guild.nunique().max()==1
    guilds=g.drop_duplicates("name").set_index("name").Guild
    families=g.drop_duplicates("name").set_index("name").family
    assert families.notna().all()
    proc=subprocess.run(["git","show",COMMIT+":"+RECEIPT],cwd=ROOT,capture_output=True)
    data=proc.stdout
    if proc.returncode:
        r=requests.get("https://raw.githubusercontent.com/zuizui0223/batter/"+COMMIT+"/"+RECEIPT,timeout=40)
        r.raise_for_status()
        data=r.content
    assert sha256(data).hexdigest()=="44ecd03254c1b851a0f5076bb0657b58f40803523a34f14e82487c722d672bef"
    result=json.loads(data)
    geo=pd.concat([pd.DataFrame(item["species"]).assign(region=region,grain=int(grain))
                   for region,levels in result["regions"].items() for grain,item in levels.items()],ignore_index=True)
    assert (geo.name.map(guilds)==geo.guild).all()
    assert np.allclose(geo.change,geo.high-geo.low)
    return guilds,families,geo


def geographic_results(geo):
    rows=[]
    for (region,grain),d in geo.groupby(["region","grain"]):
        for label,g in [("open",d[d.guild=="OA"]),("open_without_focal",d[(d.guild=="OA")&(d.name!=FOCAL)]),
                        ("open_without_Nyctalus",d[(d.guild=="OA")&(d.genus!="nyctalus")]),
                        ("edge",d[d.guild=="EA"]),("Nyctalus",d[d.genus=="nyctalus"])]:
            if g.empty:
                continue
            rows.append(dict(region=region,grain=grain,group=label,species=len(g),decline=(g.change < -1e-10).sum(),
                             unchanged=(g.change.abs()<=1e-10).sum(),increase=(g.change>1e-10).sum(),
                             mean_change_pp=100*g.change.mean(),median_change_pp=100*g.change.median()))
    save(geo,"regional_species.csv")
    save(pd.DataFrame(rows),"regional_contrasts.csv")


def training_fit(raw, K):
    panel = raw[raw.groupby(["forest","condition"]).species.transform("size")>=2]
    if panel.empty:
        return None,"no multispecies training panel"
    panel=counted(panel)
    group=panel.groupby(["forest","condition"],sort=False)
    T=block_diag(*(helmert(n) for n in group.size()))
    x=panel.x.to_numpy()
    u=T@x
    if np.max(np.abs(u))<1e-8:
        return None,"no within-panel predictor contrast"
    mean,theta=fit(panel,K)
    tip=panel.tip.to_numpy()
    fs=pd.factorize(pd.MultiIndex.from_frame(panel[["forest","species"]]))[0]
    V=theta[0]*K[np.ix_(tip,tip)]+theta[1]*(fs[:,None]==fs)+np.diag(panel.v)
    factor=cho_factor(T@V@T.T)
    inv_u=cho_solve(factor,u)
    beta=(inv_u@(T@panel.y))/(u@inv_u+1/4)
    # BLUP for the observed predictor component; subtract it when adding fixed beta*x.
    adjustment=theta[0]*(K[:,tip]@(T.T@inv_u))
    return (mean,adjustment,beta,panel.forest.nunique(),panel.species.nunique()),"ok"


def phylogenetic_reference(guild,ages,cutoff):
    records=[]
    for method,raw in guild.groupby("method"):
        panel=counted(raw[raw.groupby(["forest","condition"]).species.transform("size")>=2])
        pairs=[]
        for (site,_),d in panel.groupby(["forest","condition"]):
            for a in d[d.guild.eq("EA")].itertuples():
                for b in d[d.guild.eq("OA")].itertuples():
                    pairs.append((site,a.species,b.species,a.Index,b.Index))
        if not pairs:
            continue
        c=pd.DataFrame(pairs,columns=["forest","a","b","i","j"])
        repeats=c.groupby(["forest","a","b"]).i.transform("size")
        site_n=c[["forest","a","b"]].drop_duplicates().groupby("forest").size()
        scale=1/(c.forest.nunique()*c.forest.map(site_n)*repeats)
        w=np.zeros(len(panel))
        np.add.at(w,c.i,-scale)
        np.add.at(w,c.j,scale)
        assert np.isclose(scale.sum(),1) and np.isclose(w.sum(),0)
        t=panel.tip.to_numpy()
        site_sp=pd.factorize(pd.MultiIndex.from_frame(panel[["forest","species"]]))[0]
        observed=w@panel.y
        for tree_no,dist in enumerate(ages):
            K=1-dist/dist.max()
            _,theta=fit(panel,K)
            V=theta[0]*K[np.ix_(t,t)]+theta[1]*(site_sp[:,None]==site_sp)+np.diag(panel.v)
            sd=np.sqrt(w@V@w)
            records.append(dict(method=method,minimum=cutoff,tree=tree_no,forests=c.forest.nunique(),
                                pairs=len(c[["a","b"]].drop_duplicates()),observed_log_odds=observed,
                                null_lo=-1.96*sd,null_hi=1.96*sd,reference_two_tail=2*norm.sf(abs(observed)/sd)))
    return records


def run_folds(frame,K,kind,minimum,grain,holdout,rows,gates):
    for method,panel in frame.groupby("method"):
        @lru_cache(maxsize=None)
        def donor(excluded,genus):
            d=panel[(~panel.forest.isin(excluded))&(panel.genus!=genus)]
            if kind=="geographic":
                d=d[d.region==panel.loc[panel.forest.eq(excluded[0]),"region"].iloc[0]]
                varied=d.groupby(["forest","condition"]).x.nunique()
                if varied[varied.gt(1)].index.get_level_values("forest").nunique()<2:
                    return None,"fewer than two varying training forests in region"
            return training_fit(d,K)

        for (forest,condition),targets in panel.groupby(["forest","condition"]):
            region=targets.region.iloc[0]
            exclude=tuple(sorted(panel.loc[panel.region.eq(region),"forest"].unique())) if holdout=="continent" else (forest,)
            for left,right in combinations(targets.itertuples(),2):
                if np.isclose(left.x,right.x,atol=1e-10,rtol=0):
                    continue
                a,b=sorted([left,right],key=lambda s:s.x)
                genus=b.genus if holdout=="forest_and_OA_genus" else ""
                fit_result,status=donor(exclude,genus)
                upper=int(a.high+b.high)
                na,nb=int(a.records),int(b.records)
                if max(0,upper-na)>=min(upper,nb):
                    status="fixed test margins"
                key=dict(test=kind,minimum=minimum,grain=grain,holdout=holdout,method=method,
                         region=region,forest=forest,condition=condition,a=a.species,b=b.species)
                if status!="ok":
                    gates.append(dict(**key,reason=status))
                    continue
                m,adj,beta,nforest,nsp=fit_result
                base=m[b.tip]-m[a.tip]
                ext=base+beta*(b.x-a.x-adj[b.tip]+adj[a.tip])
                obs=pd.Series(dict(n_a=na,n_b=nb,upper=upper,upper_b=int(b.high)))
                l0,l1=table_gains(obs,[base,ext])
                def share(r):
                    return r.high/(r.high+r.low*r.effort_ratio)
                rows.append(dict(**key,train_forests=nforest,train_species=nsp,fit_beta=beta,records=na+nb,
                                 same_family=a.family==b.family if pd.notna(a.family) and pd.notna(b.family) else np.nan,
                                 predictor_gap=b.x-a.x,observed_pp=100*(share(b)-share(a)),
                                 base_delta=base,extended_delta=ext,base_gain=l0/(na+nb),extended_gain=l1/(na+nb),
                                 increment=(l1-l0)/(na+nb)))


def main(cache):
    guilds,families,geo=inputs(cache)
    geographic_results(geo)
    f=pd.read_csv(FIELD/"field_inventory.csv")
    assert set(f.forest)<=set(REGIONS)
    f["region"]=f.forest.map(REGIONS)
    f["guild"]=f.species.map(guilds)
    f["genus"]=f.species.str.split("_").str[0]
    f["family"]=f.species.map(families)
    with np.load(FIELD/"node_ages.npz") as tree:
        ages=tree["ages_ma"]
        K=(1-ages/ages.max(axis=(1,2),keepdims=True)).mean(axis=0)
        f["tip"]=f.species.map({s:i for i,s in enumerate(tree["names"])})
    f=f[f.tip.notna() & f.forest.ne("PedrasGrandes") & f.guild.isin(GUILDS)].copy()
    f["tip"]=f.tip.astype(int)
    rows,gates,nulls=[],[],[]
    for cutoff in (5,10):
        d=f[f.records.ge(cutoff)]
        guild=d[d.guild.isin(["OA","EA"])].copy()
        guild["x"]=guild.guild.eq("OA").astype(float)
        nulls.extend(phylogenetic_reference(guild,ages,cutoff))
        for holdout in ("forest","continent","forest_and_OA_genus"):
            run_folds(guild,K,"guild",cutoff,0,holdout,rows,gates)
        for grain,gr in geo.groupby("grain"):
            join=d.merge(gr[["name","region","change"]],left_on=["species","region"],right_on=["name","region"],
                         validate="many_to_one")
            join["x"]=-join.change
            run_folds(join,K,"geographic",cutoff,grain,"forest",rows,gates)
    cols=["test","minimum","grain","holdout","method"]
    scores=pd.DataFrame(rows)
    save(scores,"held_pairs.csv")
    save(pd.DataFrame(nulls),"phylogenetic_reference.csv")
    save(pd.DataFrame(gates),"support_stops.csv")
    chunks=[]
    for name,s in [("all",scores),("known_same_family",scores[scores.same_family.eq(True)])]:
        if s.empty:continue
        by=s.groupby(cols+["region","forest","a","b"],as_index=False)[["observed_pp","base_gain","extended_gain","increment"]].mean()
        summaries=by.groupby(cols+["region","forest"],as_index=False).agg(
            pairs=("a","size"),observed_pp=("observed_pp","mean"),base_gain=("base_gain","mean"),
            extended_gain=("extended_gain","mean"),increment=("increment","mean"))
        chunks.append(summaries.assign(support=name))
    forests=pd.concat(chunks,ignore_index=True)
    save(forests,"held_forests.csv")
    summary=forests.groupby(cols+["support"],as_index=False).agg(forests=("forest","size"),regions=("region","nunique"),
             improve=("increment",lambda s:(s>1e-10).sum()),observed_pp=("observed_pp","mean"),
             base_gain=("base_gain","mean"),extended_gain=("extended_gain","mean"),increment=("increment","mean"))
    save(summary,"summary.csv")


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("cache",type=Path)
    with threadpool_limits(1):
        main(ap.parse_args().cache)

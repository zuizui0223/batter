"""Enumerate the public archive and screen actual files against the fixed macro rosters."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256,md5
import argparse
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd
import requests

HERE=Path(__file__).resolve().parent
PAPER=HERE.parent
API="https://datarepository.movebank.org/server/api"
KEYS=["dspace.entity.type","dwc.ScientificName","dc.identifier.doi","mdr.study.id","sensor.name",
      "taxon.scientificName","relation.isTaxonOfDatapackage"]
SOURCE_HASH="14ace2dff03b71c20dc923a9eb293aaadc29934e21c6f11fa30d1b70e5abab92"


def query(url,params=None):
    r=requests.get(url,params=params,timeout=100)
    r.raise_for_status()
    return r.json()


def catalogue():
    def page(i):
        return query(API+"/discover/search/objects",dict(dsoType="item",size=100,page=i,sort="dc.title,ASC"))["_embedded"]["searchResult"]
    first=page(0)
    with ThreadPoolExecutor(max_workers=4) as ex:
        pages=[first]+list(ex.map(page,range(1,first["page"]["totalPages"])))
    data=[]
    for part in pages:
        for x in part["_embedded"]["objects"]:
            obj=x["_embedded"]["indexableObject"]
            data.append(dict(uuid=obj["uuid"],name=obj["name"],
                             **{k:[v["value"] for v in obj["metadata"].get(k,[])] for k in KEYS}))
    assert len(data)==len(set(v["uuid"] for v in data))==first["page"]["totalElements"]
    return data


def bundles(uid):
    bs=query(API+"/core/items/"+uid+"/bundles")["_embedded"]["bundles"]
    b=next(v for v in bs if v["name"]=="ORIGINAL")
    files=query(API+"/core/bundles/"+b["uuid"]+"/bitstreams",dict(size=100))["_embedded"]["bitstreams"]
    return [dict(name=v["name"],uuid=v["uuid"],size=v["sizeBytes"],md5=v["checkSum"]["value"]) for v in files]


def normal(name):
    return name.strip().lower().replace(" ","_")


def rosters(combine,beta_path):
    data=combine.read_bytes()
    assert sha256(data).hexdigest()==SOURCE_HASH
    traits=pd.read_csv(combine)
    cap=traits[traits.order.eq("Chiroptera")]
    names={}
    for row in cap.itertuples():
        original=normal(row.genus+" "+row.species)
        for k in [original,row.iucn2020_binomial,row.phylacine_binomial]:
            if pd.notna(k):names.setdefault(normal(k),set()).add(original)
    # Ambiguous aliases never merge taxa by guess.
    aliases={k:next(iter(v)) for k,v in names.items() if len(v)==1}
    def canon(k):return aliases.get(normal(k),normal(k))
    sets={"field89":set(pd.read_csv(PAPER/"niche_complementarity/horizontal_support.csv").species),
          "sdm16":set(pd.read_csv(PAPER/"height_sdm/map_coverage.csv").species),
          "known_pairs":set(pd.read_csv(PAPER/"pair_transfer/predictions.csv").a)|set(pd.read_csv(PAPER/"pair_transfer/predictions.csv").b),
          "global_trait_table":set(cap.genus.str.lower()+"_"+cap.species.str.lower())}
    assert sha256(beta_path.read_bytes()).hexdigest()=="f7a1677927e04c1f96f60b5ab4c4ff407539cfe7af1f9580094e36a3e1c2940f"
    beta=json.loads(beta_path.read_text())
    sets["broad_wing264"]=set(beta["wing"])
    sets["joint_traits122"]=set(beta["joint"])
    normalized={key:{canon(k) for k in val} for key,val in sets.items()}
    return canon,normalized


def main(cache,combine,refresh):
    path=cache/"catalog.json"
    if refresh or not path.exists():path.write_text(json.dumps(catalogue()),encoding="utf-8")
    data=json.loads(path.read_text(encoding="utf-8"))
    tax={x["uuid"]:x["taxon.scientificName"] for x in data if x["dspace.entity.type"]==["Taxon"]}
    canon,rs=rosters(combine,cache/"beta/macro-functional-beta-geography-v1/rosters.json")
    studies=[x for x in data if x["dspace.entity.type"]==["Datapackage"]]
    rows=[]
    unlabeled=0
    for x in studies:
        names=set(x["dwc.ScientificName"])
        for token in x["relation.isTaxonOfDatapackage"]:
            names.update(tax.get(token,[]) or ([token] if re.fullmatch(r"[A-Z][a-z]+ [a-z]+",token) else []))
        if not names:unlabeled+=1
        for sp in sorted(set(map(canon,names))):
            if not any(sp in v for v in rs.values()):continue
            doi=next(iter(x["dc.identifier.doi"]),"").split("doi.org/")[-1].removeprefix("doi:")
            rows.append(dict(uuid=x["uuid"],doi=doi,study_id="|".join(x["mdr.study.id"]),species=sp,title=x["name"],
                             sensors="|".join(x["sensor.name"]),**{k:sp in vals for k,vals in rs.items()}))
    study=pd.DataFrame(rows).sort_values(["doi","species"])
    study.to_csv(HERE/"archive_species.csv",index=False)
    stats={k:dict(roster=len(v),archive_species=int(study[study[k]].species.nunique()),
                  packages=int(study[study[k]].uuid.nunique())) for k,v in rs.items()}
    (HERE/"archive_summary.json").write_text(json.dumps(dict(items=len(data),packages=len(studies),
        no_structured_taxon=unlabeled,cohorts=stats),indent=2)+"\n")
    return study


def audit_files(study,cache):
    meta_file=cache/"files.json"
    bb=json.loads(meta_file.read_text()) if meta_file.exists() else {}
    field=pd.read_csv(PAPER/"niche_complementarity/forest_pairs.csv")
    present=pd.concat([field[["forest",k]].rename(columns={k:"species"}) for k in ["a","b"]]).drop_duplicates()
    ref=pd.read_csv(PAPER.parent/"resource_climate_layers/field.csv")
    extra=pd.read_csv(PAPER.parent/"integrated_layer_transfer/external.csv")
    centers=pd.concat([ref,extra]).groupby("forest")[["lon","lat"]].median()
    rows=[]
    for uid,g in study[study.field89].groupby("uuid"):
        if uid not in bb:bb[uid]=bundles(uid)
        files=[v for v in bb[uid] if v["name"].lower().endswith(".csv") and not any(
            s in v["name"].lower() for s in ["reference","heart-rate","acceleration","-acc"])]
        for v in files:
            p=cache/(v["uuid"]+".csv")
            if not p.exists():
                r=requests.get(API+"/core/bitstreams/"+v["uuid"]+"/content",timeout=120)
                r.raise_for_status()
                p.write_bytes(r.content)
            assert md5(p.read_bytes()).hexdigest()==v["md5"]
            t=pd.read_csv(p,low_memory=False)
            if not {"location-long","location-lat","timestamp"}<=set(t):continue
            if "visible" in t:t=t[t.visible.astype(str).str.lower().isin(["true","1"])]
            for col in [c for c in t if c.endswith("marked-outlier")]:
                t=t[~t[col].astype(str).str.lower().isin(["true","1"])]
            for r in g.itertuples():
                taxon_col="individual-taxon-canonical-name"
                if taxon_col in t:
                    event_taxon=t[taxon_col].fillna("").map(normal)
                    # This single-species DOI spells the name with one terminal i in the CSV.
                    if r.doi=="10.5441/001/1.62h1f7k9":
                        event_taxon=event_taxon.replace("myotis_daubentoni","myotis_daubentonii")
                    sub=t[event_taxon.eq(r.species)]
                else:
                    # Accept a file without an event taxon only in a single-species package.
                    assert len(study[study.uuid.eq(uid)])==1 and r.doi=="10.5441/001/1.52nn82r9"
                    sub=t
                sub=sub.dropna(subset=["timestamp","location-long","location-lat"])
                hs=[k for k in ["height-above-ellipsoid","height-above-msl","height_true"] if k in sub]
                nheight=sub[hs].apply(pd.to_numeric,errors="coerce").notna().any(axis=1).sum() if hs else 0
                sites=set(present[present.species.eq(r.species)].forest)
                measured=sorted(sites&set(centers.index))
                mind=np.inf
                for site in measured:
                    x,y=np.radians(centers.loc[site])
                    dx=np.radians(sub["location-long"].to_numpy())-x
                    lat=np.radians(sub["location-lat"].to_numpy())
                    a=np.sin((lat-y)/2)**2+np.cos(lat)*np.cos(y)*np.sin(dx/2)**2
                    if len(a):mind=min(mind,12742*np.arcsin(np.sqrt(np.clip(a,0,1))).min())
                rows.append(dict(doi=r.doi,species=r.species,file_id=v["uuid"],md5=v["md5"],timestamps_xy=len(sub),
                         n_height=nheight,height_columns="|".join(hs),forest_centers_checked=len(measured),
                         centers_unavailable="|".join(sorted(sites-set(measured))),within_25km=bool(mind<=25) if np.isfinite(mind) else None))
    pd.DataFrame(rows).to_csv(HERE/"archive_file_check.csv",index=False)
    meta_file.write_text(json.dumps(bb),encoding="utf-8")


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("cache",type=Path)
    ap.add_argument("combine",type=Path)
    ap.add_argument("--refresh",action="store_true")
    a=ap.parse_args()
    a.cache.mkdir(exist_ok=True,parents=True)
    audit_files(main(a.cache,a.combine,a.refresh),a.cache)

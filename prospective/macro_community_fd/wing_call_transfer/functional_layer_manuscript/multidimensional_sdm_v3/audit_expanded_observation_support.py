"""MD3E: expanded exact-roster, exact-cube public observation support; no ecological fit."""
import hashlib, json, re, sys, zipfile
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
import requests
from netCDF4 import Dataset
from pyproj import Transformer
from urllib.parse import quote

inp, out = map(Path, sys.argv[1:3])
out.mkdir(parents=True, exist_ok=True)
R = {"status": "START", "protocol_commit": "bc2bcfabafc2b842175bb2f56954ee969ad81259",
     "source_doi": "10.15468/dl.8yrbe7", "parts": [],
     "ecological_fit": False, "occupancy_calibration": False, "vertical_calibration": False}
def need(ok, msg):
    if not ok:
        raise ValueError(msg)
def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()
def member(path, expected, name, mh):
    need(digest(path) == expected, "archive checksum " + path.name)
    with zipfile.ZipFile(path) as z:
        need(z.testzip() is None, "CRC " + path.name)
        n = [n for n in z.namelist() if Path(n).name == name]
        need(len(n) == 1, "member " + name)
        b = z.read(n[0])
    need(hashlib.sha256(b).hexdigest() == mh, "member checksum " + name)
    return b
def save(status):
    R["status"] = status
    (out / "receipt.json").write_text(json.dumps(R, indent=2, allow_nan=False) + "\n")
    print("MD3E_STAGE", status, flush=True)
def textsql(v):
    return "'" + str(v).replace("'", "''") + "'"
def stablefold(values):
    keys = sorted(set(values), key=lambda v: (hashlib.sha256(("MD3A:"+str(v)).encode()).hexdigest(), str(v)))
    return {v: i % 3 for i, v in enumerate(keys)}
def counts(g):
    return {"incidences": int(len(g)), "species": int(g.species.nunique()),
            "blocks": int(g.block.nunique()), "sources": int(g.source.nunique())}

def main():
    ncpath = inp / "md3d.nc"
    ncpath.write_bytes(member(inp / "md3d.zip",
        "e27181bec6d9b3348744b959fc0747a966165a38fcc89b33d6a62eba1bbbbdb2",
        "multidimensional_sdm_full.nc", "ee5e5f85f053783aa5bb23950ec52238b32943c936c55a3d878e5f1af5268b0d"))
    with Dataset(ncpath) as nc:
        allnames = nc["species"][:].tolist()
        rc = np.column_stack([nc["row"][:], nc["col"][:]]).astype(int)
        xy = np.column_stack([nc["x"][:], nc["y"][:]]).astype(float)
        common = np.asarray(nc["common_support"][:], dtype=bool)
        old=np.asarray(nc["original_atlas"][:],bool)
        hull=np.asarray(nc["inside_original_hull"][:],bool)
        marg=~np.asarray(nc["vertical_extrapolation"][:],bool).any(1)
    need(old.sum()==17007 and common.shape==(53941,29) and rc.shape==(53941,2),"MD3D shape")
    names = [n for n, valid in zip(allnames, common.any(0)) if valid]
    need(len(names) == 28 and set(allnames)-set(names) == {"pteronotus_parnellii"}, "MD2 roster")
    need(int(common.sum())*7 == 8635417 and int(common[old].sum())*7==2818011, "MD3D support count")
    need(len(set(map(tuple, rc))) == 53941, "unique cells")
    tx = xy[:,0] - (rc[:,1]+.5)*12000
    ty = xy[:,1] + (rc[:,0]+.5)*12000
    x0, y0 = float(np.median(tx)), float(np.median(ty))
    need(np.max(np.abs(tx-x0)) < 1e-4 and np.max(np.abs(ty-y0)) < 1e-4, "native grid transform")
    cellmap = {tuple(v): i for i,v in enumerate(rc)}
    speciesmap = {n:i for i,n in enumerate(allnames)}
    inv = json.loads(member(inp / "gbif.zip",
        "9cbf03a3a72916ad4fd1195fadc920a92dfbf930ef6238893f76957754ac44b5",
        "object_inventory.json", "14692b344c86a9f392f987924921d2c4cc723483a1669d808192d5003b0a3fae"))
    need(len(inv)==8 and sum(o["size"] for o in inv)==9077637625, "inventory")
    urls=[]
    for o in inv:
        u="https://gbif-public-data.s3.us-east-1.amazonaws.com/"+quote(o["key"],safe="/=")
        h=requests.head(u,timeout=(15,40));h.raise_for_status()
        need(int(h.headers["Content-Length"])==o["size"] and h.headers["ETag"].strip('"')==o["etag"].strip('"'),"original object mismatch")
        urls.append(u)
    R["inputs"]={"objects_verified":8,"cube_cells":len(rc),"taxa":names,"common_species_cells":int(common.sum())}
    con=duckdb.connect()
    con.execute("INSTALL httpfs; LOAD httpfs; SET threads=3; SET memory_limit='4GB'; SET preserve_insertion_order=false")
    cols={v[0].lower():v[0] for v in con.execute("DESCRIBE SELECT * FROM read_parquet("+textsql(urls[0])+",hive_partitioning=false)").fetchall()}
    required=set("gbifid datasetkey species specieskey order decimallatitude decimallongitude coordinateuncertaintyinmeters eventdate basisofrecord occurrencestatus hasgeospatialissues license".split())
    need(required<=set(cols),"required GBIF schema")
    c=lambda k:'"'+cols[k]+'"'
    t=lambda k:"coalesce(CAST("+c(k)+" AS VARCHAR),'')" if k in cols else "''"
    sp="lower(trim("+t("species")+"))"
    d="TRY_CAST("+c("eventdate")+" AS DATE)"
    status="upper(replace("+t("occurrencestatus")+",' ',''))"
    basis="upper(replace("+t("basisofrecord")+",' ','_'))"
    filters=[c("order")+"='Chiroptera'",sp+" IN ("+",".join(textsql(n.replace("_"," ")) for n in names)+")",
        c("decimallatitude")+" BETWEEN -51.6 AND 51.6",c("decimallongitude")+" BETWEEN -180 AND 180",
        c("coordinateuncertaintyinmeters")+" BETWEEN 0.000001 AND 500",
        d+" BETWEEN DATE '2019-04-17' AND DATE '2023-03-16'",
        status+" IN ('PRESENT','DETECTED','ABSENT')",
        basis+" IN ('HUMAN_OBSERVATION','MACHINE_OBSERVATION','OBSERVATION')",
        "TRY_CAST("+c("hasgeospatialissues")+" AS BOOLEAN)=false",
        c("gbifid")+" IS NOT NULL", c("specieskey")+" IS NOT NULL",c("datasetkey")+" IS NOT NULL",
        t("license")+" IN ('CC0_1_0','CC_BY_4_0','CC_BY_NC_4_0')"]
    contexts=[k for k in ["occurrenceremarks","behavior","habitat","locality","samplingprotocol","establishmentmeans"] if k in cols]
    need(bool(contexts),"missing context fields")
    desc="lower(concat_ws(' ', "+", ".join(t(k) for k in contexts)+"))"
    pattern=r"\b(captive|captivity|zoo|rehabilitation|roost|roosting|roosts|hibernation|hibernaculum|hibernacula|bat box|batbox|maternity colony)\b"
    projection=", ".join([t("gbifid")+" AS id",sp+" AS species",t("specieskey")+" AS species_key",
        c("decimallongitude")+" AS lon",c("decimallatitude")+" AS lat",t("datasetkey")+" AS source",
        "CAST("+d+" AS VARCHAR) AS day",t("eventdate")+" AS date_repr",
        status+" AS status",basis+" AS basis",t("samplingprotocol")+" AS protocol",
        t("eventid")+" AS event_id",t("samplingeffort")+" AS effort",
        "regexp_matches("+desc+","+textsql(pattern)+") AS context_flag"])
    R["metadata_columns"]={k:k in cols for k in ["samplingprotocol","eventid","samplingeffort","eventdate"]}
    R["context_fields"]=contexts
    R["filter_sql"]=filters
    ids=set()
    taxkeys={}
    rows=[]
    proj=Transformer.from_crs(4326,6933,always_xy=True)
    for i,u in enumerate(urls):
        save("SCAN_PART_"+str(i+1))
        q=con.execute("SELECT "+projection+" FROM read_parquet("+textsql(u)+",hive_partitioning=false) WHERE "+" AND ".join(filters)).fetchdf()
        need(len(q)<=3000000,"per-part row cap")
        need(not q.id.duplicated().any() and not ids.intersection(q.id),"duplicate GBIF IDs")
        ids.update(q.id)
        q["species"]=q.species.str.replace(" ","_",regex=False)
        for n,k in zip(q.species,q.species_key):
            taxkeys.setdefault(n,set()).add(k)
        x,y=proj.transform(q.lon.to_numpy(),q.lat.to_numpy())
        need(np.isfinite(x).all() and np.isfinite(y).all(),"coordinate transform")
        fx=(x-x0)/12000;fy=(y0-y)/12000
        rr=np.floor(fy).astype(int);cc=np.floor(fx).astype(int)
        cell=np.array([cellmap.get((a,b),-1) for a,b in zip(rr,cc)],dtype=int)
        margin=np.minimum(np.minimum(fx%1,1-fx%1),np.minimum(fy%1,1-fy%1))*12000
        in_cube=cell>=0
        in_common=np.zeros(len(q),dtype=bool)
        ii=np.flatnonzero(in_cube)
        in_common[ii]=common[cell[ii],np.array([speciesmap[n] for n in q.species.iloc[ii]],dtype=int)]
        strict=in_common&(margin>=1000)&~q.context_flag.fillna(False).to_numpy(dtype=bool)
        R["parts"].append({"part":i+1,"filtered":int(len(q)),"cube":int(in_cube.sum()),"common":int(in_common.sum()),
                           "common_margin":int((in_common&(margin>=1000)).sum()),"strict":int(strict.sum())})
        z=q.loc[strict,["species","species_key","source","day","date_repr","status","basis","protocol","event_id","effort"]].copy()
        z["cell"]=cell[strict]
        rows.append(z)
        del q
    con.close()
    bad={n for n,keys in taxkeys.items() if len(keys)!=1}
    bykey={}
    for n,keys in taxkeys.items():
        for key in keys:bykey.setdefault(key,set()).add(n)
    for ns in bykey.values():
        if len(ns)>1:bad.update(ns)
    z=pd.concat(rows,ignore_index=True)
    R["census"]={"unique_filtered_ids":len(ids),"observed_exact_names":len(taxkeys),
        "missing_names":sorted(set(names)-set(taxkeys)),"conflicting_names":sorted(bad),
        "strict_before_taxonomy":len(z)}
    z=z.loc[~z.species.isin(bad)].copy()
    p=z.protocol.fillna("").str.strip().str.lower()
    a=p.str.contains(r"\b(acoustic|acoustical|ultrasonic|ultrasound|bat detector|echolocation|sound recording)\b",regex=True)
    cpt=p.str.contains(r"\b(mist[\s-]*net(?:s|ting)?|harp[\s-]*trap(?:s|ping)?|capture|netting|live[\s-]*trap)\b",regex=True)
    z["channel"]=np.select([a&cpt,a,cpt,p.eq("")],["both","acoustic","capture","unreported"],default="other")
    z["month"]=z.day.str.slice(0,7)
    z["block"]=[str(r//16)+":"+str(c//16) for r,c in rc[z.cell.to_numpy(dtype=int)]]
    z["event_meta"]=z.event_id.str.strip().ne("")&z.effort.str.strip().ne("")&z.date_repr.str.match(r"^\d{4}-\d{2}-\d{2}(?:$|[T ])")
    z["present"]=z.status.isin(["PRESENT","DETECTED"])
    R["census"]["strict_after_taxonomy"]=len(z)
    need(len(ids)==4363 and int(old[z.cell.to_numpy(dtype=int)].sum())==143,"MD3A replay")
    R["domain_census"]={}
    for tag,mask in {"all":np.ones(len(rc),bool),"old":old,"new":~old,"both_vertical_flags_clear":hull&marg,"new_both_clear":~old&hull&marg}.items():
        g=z[mask[z.cell.to_numpy(dtype=int)]]
        R["domain_census"][tag]={"records":len(g),"positive":int(g.present.sum()),"absent":int((~g.present).sum()),"species":int(g.species.nunique()),"cells":int(g.cell.nunique()),"blocks":int(g.block.nunique()),"sources":int(g.source.nunique()),"channels":{str(k):int(v) for k,v in g.channel.value_counts().items()}}
    R["provider_metadata"]=[]
    for source,g in z.groupby("source"):
        d={"records":len(g),"species":int(g.species.nunique()),"cells":int(g.cell.nunique()),"blocks":int(g.block.nunique())}
        try:
            resp=requests.get("https://api.gbif.org/v1/dataset/"+source,timeout=15);resp.raise_for_status();md=resp.json()
            d.update(title=md.get("title"),doi=md.get("doi"),type=md.get("type"),methodology=str(md.get("samplingDescription") or md.get("methodology") or "")[:3000])
        except Exception as exc:d["metadata_stop"]=type(exc).__name__
        R["provider_metadata"].append(d)
    R["provider_metadata"].sort(key=lambda x:-x["records"])
    R["record_counts"]=[]
    for (n,ch),g in z.groupby(["species","channel"]):
        R["record_counts"].append({"species":n,"channel":ch,"records":int(len(g)),"positive":int(g.present.sum()),
            "absent":int((~g.present).sum()),"event_metadata_complete":int(g.event_meta.sum()),"sources":int(g.source.nunique()),
            "cells":int(g.cell.nunique())})
    R["channel_support"]={}
    for ch in ["acoustic","capture"]:
        q=z.loc[(z.channel==ch)&z.present].drop_duplicates(["species","source","month","cell"]).copy()
        per=[{"species":n,**counts(g)} for n,g in q.groupby("species")]
        good={v["species"] for v in per if v["incidences"]>=20 and v["blocks"]>=5 and v["sources"]>=3}
        g=q.loc[q.species.isin(good)].copy()
        summary=counts(g)
        bf,sf=stablefold(g.block),stablefold(g.source)
        covered=0;splits=[]
        if len(g):
            g["bf"]=g.block.map(bf);g["sf"]=g.source.map(sf)
            for i in range(3):
                for j in range(3):
                    train=g[(g.bf!=i)&(g.sf!=j)]
                    test=g[(g.bf==i)&(g.sf==j)]
                    n=int(test.species.isin(set(train.species)).sum())
                    covered+=n
                    splits.append({"block_fold":i,"source_fold":j,"train":len(train),"test":len(test),"test_with_training_label":n})
        coverage=covered/len(g) if len(g) else 0.0
        multi=q.groupby(["source","month","cell"]).species.nunique()
        gate=summary["species"]>=8 and summary["blocks"]>=12 and summary["sources"]>=5 and coverage>=.8
        R["channel_support"][ch]={"per_species":per,"eligible_species":sorted(good),"eligible":summary,
             "multilabel_contexts":int((multi>=2).sum()),"folds":splits,"coverage":coverage,"candidate":bool(gate)}
    e=z.loc[z.event_meta&z.channel.isin(["acoustic","capture"])].copy()
    repeated=[]
    for (ch,n,source,cell),g in e.groupby(["channel","species","source","cell"]):
        if g.day.nunique()>=3 and g.event_id.nunique()>=3 and g.present.any() and (~g.present).any():
            repeated.append((ch,n,source,cell))
    R["event_support"]={"complete_record_count":len(e),"preliminary_species_source_cell_channel_groups":len(repeated),
        "species":len({v[1] for v in repeated}),"sources":len({v[2] for v in repeated}),
        "channels":sorted({v[0] for v in repeated}),"site_identity_verified":False,
        "note":"Date representation may be GBIF-normalized; repeated cell is not repeated station. No implicit absences."}
    R["candidate_channels"]=[ch for ch,v in R["channel_support"].items() if v["candidate"]]
    save("CONDITIONAL_MODEL_CANDIDATE" if R["candidate_channels"] else "SUPPORT_STOP")
try:
    main()
except Exception as exc:
    R["error_type"]=type(exc).__name__
    save("EXECUTION_STOP")
    raise

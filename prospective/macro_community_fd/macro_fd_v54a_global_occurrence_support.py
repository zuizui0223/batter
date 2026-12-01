"""V54A: fixed worldwide GBIF occurrence and target-group support census, no ecological scores."""
import collections as C
import csv
import hashlib
import io
import json
import os
import re
import tempfile
import zipfile
from pathlib import Path
from urllib.parse import quote

import duckdb
import numpy as np
import pandas as pd
import requests
from pyproj import Transformer
from macro_fd_v51a_polygon_source import pinned_json, norm

OUT=Path("macro_fd_v54a_result.json")
BASE="https://gbif-public-data.s3.us-east-1.amazonaws.com/"
INV_SHA="14692b344c86a9f392f987924921d2c4cc723483a1669d808192d5003b0a3fae"
OLD_ZIP="9cbf03a3a72916ad4fd1195fadc920a92dfbf930ef6238893f76957754ac44b5"
OLD_CHECK="0071a731cd65bf68db09d514a9107572e16b738ccfc52d9b4edb908ca56293b9"
# Replay whitelist copied verbatim from the pinned V44 source (not a worldwide filter).
OLD_REG={
 "Europe":("AD AL AT BE BA BG BY HR CZ DK EE FI FR DE GR HU IE IT LV LI LT LU MT MD MC ME NL MK NO PL PT RO SM RS SK SI ES SE CH UA GB VA".split(),(-12,35,32,71),219960),
 "North_America":(["US","CA","MX"],(-130,15,-60,51.6),5514),
 "East_Asia":(["CN","JP","MN","KP","KR","TW"],(73,15,146,51.6),389)}
REG={"Europe":(-12,40,35,72),"North_America":(-170,-50,15,70),"East_Asia":(73,146,15,60),"South_America":(-90,-30,-60,15),"Africa":(-20,52,-35,35),"Australasia":(110,180,-50,-10)}
OBS={"HUMAN_OBSERVATION","MACHINE_OBSERVATION","OBSERVATION"}
LICENSE={"CC_BY_4_0","CC0_1_0","CC_BY_NC_4_0"}
MISSING={"","na","n/a","null","unknown","not recorded","not available","none","nan"}
METHODS={"all":None,"known":("acoustic","capture","specimen"),"acoustic":("acoustic",),"capture_specimen":("capture","specimen"),"capture":("capture",),"specimen":("specimen",),"mixed":("mixed",),"unknown":("unknown",)}
GC=["region","provider","yr","bx","by","method"]
CELL=["cx","cy"]
ROOST=r"\b(roost|roosting|roost count|hibernaculum|hibernation|winter census|maternity colony|emergence count|cave count|bat box check|bat box inspection)\b"
CAPTIVE=r"\b(captive|captivity|zoo specimen|in captivity|rehabilitation|animal rescue)\b"
ACOUSTIC=r"\b(acoustic|ultrasound|ultrasonic|echolocation|bat detector|sound recording|audio|bat pass|bat passes|passive acoustic)\b"
CAPTURE=r"\b(mist net|mist-net|harp trap|captured|capture|ringing|banding|hand net)\b"

def sha(b):return hashlib.sha256(b).hexdigest()
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))+"\n")
    print("V54A_STAGE",o["status"],flush=True)
def lit(x):return "'"+str(x).replace("'","''")+"'"
def archive(i,digest,cap):
    u=f"https://api.github.com/repos/zuizui0223/batter/actions/artifacts/{i}/zip"
    with requests.get(u,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"},stream=True,timeout=(20,90)) as r:
        r.raise_for_status();b=bytearray()
        for x in r.iter_content(65536):
            b.extend(x);assert len(b)<=cap,"artifact cap"
    assert sha(b)==digest,"artifact hash mismatch"
    z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None
    return z
def roster(o):
    v34=pinned_json(15311020232,"94098899d8cacb670adcf5256616cb291a513dea6702f58633e25ac806042143","macro_fd_v34_result.json","2db3810d9e323f62e6b5e2a384b1fb6ffe3711785ab6bef534cf9fff8c2b02f1")
    v50=pinned_json(15391250147,"fd181a49fd0f117f7b5fed50301441d9016c383045d147cbb52040b02ddb3070","macro_fd_v50_result.json","939042f1b020351d678038eed2f76f34ec41ad98d834378d2860b55289b9f6fc")
    names=set(v34["roster"]["joint_names"]);excluded=set(v50["excluded_names"])
    with archive(15310012081,"81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4",2*1024**2) as z:
        assert json.loads(z.read("receipt.json"))["document_sha256"]=="57db901cdf23124ba02355a6b54622ee741c9258707e2400219d9dcb57560f16"
        raw=z.read("candidate_table.csv")
    rows=list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
    fam={norm(r["Species"]):r["Family"].strip().casefold() for r in rows}
    assert len(names)==161 and len(fam)==329 and names<=set(fam)
    assert {s for s in names if fam[s] in {"rhinolophidae","hipposideridae"} or s.startswith("plecotus_")}==excluded
    o["traits"]={"n":len(names),"excluded":len(excluded),"genera":len({s.split("_")[0] for s in names}),"families":len({fam[s] for s in names}),"acoustic_member_sha256":sha(raw)}
    return names,excluded,fam

def textcol(d,k):
    return d[k].fillna("").astype(str).str.strip().str.casefold()
def flags(d):
    txt=textcol(d,"samplingprotocol")+" "+textcol(d,"occurrenceremarks")+" "+textcol(d,"behavior")
    d["roost"]=txt.str.contains(ROOST,regex=True)
    d["captive"]=txt.str.contains(CAPTIVE,regex=True)|textcol(d,"establishmentmeans").str.contains(r"captive|cultivated|managed",regex=True)
    a=txt.str.contains(ACOUSTIC,regex=True);c=txt.str.contains(CAPTURE,regex=True);s=d.basis.eq("PRESERVED_SPECIMEN")
    d["method"]=np.select([a&(c|s),s,c,a],["mixed","specimen","capture","acoustic"],default="unknown")
    for k in ("eventid","samplingprotocol","samplingeffort","samplesizevalue","samplesizeunit"):
        d[k+"_present"]=~textcol(d,k).isin(MISSING)
    return d

def extract(o):
    with archive(15011316511,OLD_ZIP,12*1024**2) as z,tempfile.TemporaryDirectory() as tmp:
        inv=z.read("object_inventory.json");ck=z.read("checkpoint.json")
        assert sha(inv)==INV_SHA and sha(ck)==OLD_CHECK
        objects=json.loads(inv);old=json.loads(ck)
        report=json.loads(z.read("report.json"))
        assert report["snapshot_date"]=="2026-08-01" and report["source_file_count"]==8
        assert len(objects)==len(old)==8 and sum(a["size"] for a in objects)==9077637625
        assert set(report["mammal_partitions"])=={report["selected_partitions"][0],report["selected_partitions"][0].replace("Mammalia__PARTIAL","Mammalia_Rodentia")}
        assert report["selected_partitions"][0].endswith("Mammalia__PARTIAL/")
        urls=[]
        for a in objects:
            u=BASE+quote(a["key"],safe="/=")
            h=requests.head(u,timeout=(15,40));h.raise_for_status()
            assert int(h.headers["Content-Length"])==a["size"] and h.headers["ETag"].strip('"')==a["etag"].strip('"')
            urls.append(u)
        o["source"]={"doi":"10.15468/dl.8yrbe7","snapshot":"2026-08-01","verified_objects":len(urls),"bytes":sum(a["size"] for a in objects),"inventory_sha256":INV_SHA,"old_artifact_sha256":OLD_ZIP}
        con=duckdb.connect()
        con.execute("INSTALL httpfs; LOAD httpfs; SET threads=3; SET memory_limit='4GB'; SET preserve_insertion_order=false")
        source=lambda u:"read_parquet("+lit(u)+",hive_partitioning=false)"
        cols={r[0].lower():r[0] for r in con.execute("DESCRIBE SELECT * FROM "+source(urls[0])).fetchall()}
        req=["gbifid","species","specieskey","datasetkey","countrycode","continent","order","decimallongitude","decimallatitude","eventdate","coordinateuncertaintyinmeters","occurrencestatus","basisofrecord","hasgeospatialissues","license","eventid","samplingprotocol","occurrenceremarks","behavior","establishmentmeans","samplingeffort","samplesizevalue","samplesizeunit"]
        assert set(req)<=set(cols),"snapshot schema missing required field"
        Cc=lambda k:'"'+cols[k]+'"'
        date="TRY_CAST("+Cc("eventdate")+" AS DATE)"
        basis="upper(replace(CAST("+Cc("basisofrecord")+" AS VARCHAR),' ','_'))"
        status="upper(replace(CAST("+Cc("occurrencestatus")+" AS VARCHAR),' ',''))"
        filters=[Cc("order")+"='Chiroptera'",date+" BETWEEN DATE '2019-04-17' AND DATE '2025-12-31'",Cc("coordinateuncertaintyinmeters")+" BETWEEN 0.000001 AND 1000",
                 Cc("decimallongitude")+" BETWEEN -180 AND 180",Cc("decimallatitude")+" BETWEEN -90 AND 90",status+" IN ('PRESENT','DETECTED')",
                 basis+" IN ('HUMAN_OBSERVATION','MACHINE_OBSERVATION','OBSERVATION','PRESERVED_SPECIMEN')","TRY_CAST("+Cc("hasgeospatialissues")+" AS BOOLEAN)=false",
                 Cc("species")+" IS NOT NULL",Cc("specieskey")+" IS NOT NULL",Cc("gbifid")+" IS NOT NULL"]
        proj=[f"CASE WHEN {date}<=DATE '2023-03-16' THEN 'primary' ELSE 'post' END AS period",f"year({date}) AS yr",
              Cc("decimallongitude")+" AS lon",Cc("decimallatitude")+" AS lat",Cc("coordinateuncertaintyinmeters")+" AS unc",basis+" AS basis"]
        for k in ("gbifid","species","specieskey","datasetkey","countrycode","continent","license","eventid","samplingprotocol","occurrenceremarks","behavior","establishmentmeans","samplingeffort","samplesizevalue","samplesizeunit"):
            proj.append("CAST("+Cc(k)+" AS VARCHAR) AS "+k)
        o["filters"]=filters;o["duckdb_version"]=duckdb.__version__;o["partitions"]=[]
        total=0;frames=[];replay=C.Counter();rf=C.Counter()
        for i,u in enumerate(urls):
            d=con.execute("SELECT "+",".join(proj)+" FROM "+source(u)+" WHERE "+" AND ".join(filters)).df()
            total+=len(d);assert total<=3000000,"global extraction row cap"
            d=flags(d)
            original=d.period.eq("primary")&(d.unc<=500)&d.basis.isin(OBS)
            counts={}
            for region,(countries,(lo,bot,hi,top),expected) in OLD_REG.items():
                k=original&d.countrycode.isin(countries)&d.lon.between(lo,hi)&d.lat.between(bot,top)
                counts[region]=int(k.sum());replay[region]+=counts[region]
                if region=="Europe":
                    rf["roost"]+=int(d.loc[k,"roost"].sum());rf["captive"]+=int(d.loc[k,"captive"].sum())
                    assert old[i]["object"]==objects[i]["key"]
                    b=z.read("subsets/"+old[i]["file"])
                    assert sha(b)==old[i]["sha256"]
                    p=Path(tmp)/old[i]["file"];p.write_bytes(b)
                    ids=set(con.execute("SELECT CAST(gbifid AS VARCHAR) AS gid FROM "+source(str(p))).fetchnumpy()["gid"].tolist())
                    p.unlink()
                    now=set(d.loc[k,"gbifid"])
                    diag={"index":i,"expected":len(ids),"observed":len(now),"missing":len(ids-now),"extra":len(now-ids)}
                    o["current_europe_replay"]=diag
                    save(o)
                    assert len(ids)==old[i]["rows"] and now==ids,"old European ID set mismatch"
            rec={"index":i,"rows":len(d),"old_regional_replay":counts,"europe_exact_ids":True}
            o["partitions"].append(rec)
            # Drop raw observation strings after flagging; never export raw rows.
            d=d.drop(columns=["eventid","samplingprotocol","occurrenceremarks","behavior","establishmentmeans","samplingeffort","samplesizevalue","samplesizeunit"])
            frames.append(d)
            o["status"]="EXTRACT_"+str(i+1);save(o)
        con.close()
    assert all(replay[r]==a[2] for r,a in OLD_REG.items()),"old regional count mismatch"
    assert rf=={"roost":684,"captive":0},"old context flag mismatch"
    o["replay"]={"counts":dict(replay),"flags":dict(rf),"europe_ID_sets_exact":True}
    d=pd.concat(frames,ignore_index=True);del frames
    assert len(d)==total and d.gbifid.nunique()==len(d),"duplicate global GBIF IDs"
    o["raw_extraction"]={"records":len(d),"period_counts":d.period.value_counts().to_dict(),"basis_counts":d.basis.value_counts().to_dict()}
    return d

def prepare(d,o):
    d["label"]=textcol(d,"species").str.replace(r"\s+","_",regex=True)
    d["provider"]=d.datasetkey.fillna("").astype(str).str.strip()
    namekeys=d.groupby("label").specieskey.nunique()
    keynames=d.groupby("specieskey").label.nunique()
    valid=d.label.str.fullmatch(r"[a-z-]+_[a-z-]+")&d.label.isin(namekeys[namekeys==1].index)&d.specieskey.isin(keynames[keynames==1].index)
    attr={}
    def step(name,k):
        attr[name]=int(k.sum())
        return k
    k=step("exact_taxonomy",valid)
    k=step("license_provider",k&d.license.isin(LICENSE)&~textcol(d,"provider").isin(MISSING))
    k=step("nonzero_location_positive_id",k&~((d.lon==0)&(d.lat==0))&(pd.to_numeric(d.gbifid,errors="coerce")>0))
    k=step("no_explicit_roost_captive",k&~(d.roost|d.captive))
    o["screen_attrition"]=attr
    o["raw_flags"]={p:{x:int(z[x].sum()) for x in ("roost","captive","eventid_present","samplingprotocol_present","samplingeffort_present","samplesizevalue_present","samplesizeunit_present")} for p,z in d.groupby("period")}
    d=d.loc[k].copy()
    p=Transformer.from_crs(4326,6933,always_xy=True)
    inv=Transformer.from_crs(6933,4326,always_xy=True)
    x,y=p.transform(d.lon.to_numpy(),d.lat.to_numpy());assert np.isfinite(x).all() and np.isfinite(y).all()
    d["cx"]=np.floor(x/1000).astype(np.int32);d["cy"]=np.floor(y/1000).astype(np.int32)
    d["bx"]=d.cx//200;d["by"]=d.cy//200
    lo=inv.transform(np.zeros(len(d)),d.cy.to_numpy()*1000.)[1];hi=inv.transform(np.zeros(len(d)),(d.cy.to_numpy()+1)*1000.)[1]
    dom=(lo>=-51.6)&(hi<=51.6)
    o["screened_world"]={p:{"records":len(z),"species":int(z.label.nunique()),"providers":int(z.provider.nunique()),"methods":z.method.value_counts().to_dict(),"continent":z.continent.fillna("unknown").value_counts().to_dict()} for p,z in d.groupby("period")}
    d=d.loc[dom].copy()
    d["region"]="other"
    for r,(lo,hi,bot,top) in REG.items():
        q=d.lon.between(lo,hi)&(d.lat>=bot)&(d.lat<top)
        assert d.loc[q,"region"].eq("other").all()
        d.loc[q,"region"]=r
    return d[["period","unc","region","provider","yr","bx","by","method","cx","cy","label"]]

def matched_rows(d,names):
    u=d[GC+CELL+["label"]].drop_duplicates()
    cell=u.groupby(GC+CELL,sort=False).size().rename("n_labels").reset_index()
    total=cell.groupby(GC,sort=False).size().rename("total_cells").reset_index()
    f=u[u.label.isin(names)].merge(cell,on=GC+CELL,how="left",validate="many_to_one")
    f["exclusive"]=f.n_labels.eq(1).astype(np.int8)
    group=f.groupby(GC+["label"],sort=False).agg(focal=("label","size"),exclusive=("exclusive","sum")).reset_index().merge(total,on=GC,validate="many_to_one")
    group["reference"]=group.total_cells-group.exclusive
    diff=group.total_cells-group.focal+group.exclusive
    keep=group[(group.focal>=5)&(group.reference>=5)&(diff>0)]
    valid=f.merge(keep[GC+["label"]],on=GC+["label"],how="inner",validate="many_to_one")
    return u,f,valid,keep

def species_stats(f,matched=False):
    if not len(f):return {}
    uniq=f[["region","label","bx","by",*CELL]].drop_duplicates()
    block=uniq.groupby(["region","label","bx","by"],sort=False).size().rename("cells").reset_index()
    good=block[block.cells>=5].groupby(["region","label"]).size()
    cells=uniq.groupby(["region","label"]).size()
    providers=f[["region","label","provider"]].drop_duplicates().groupby(["region","label"]).size()
    ans={}
    for (r,s),n in cells.items():
        nb=int(good.get((r,s),0));npv=int(providers.loc[(r,s)])
        ans[(r,s)]={"cells":int(n),"blocks_ge5":nb,"providers":npv,"pass":bool(n>=30 and nb>=4 and (npv>=2 if matched else True))}
    return ans

def gate(rows,excluded,fam):
    rows=set(rows)
    reduced={(r,s) for r,s in rows if s not in excluded}
    def stats(v):
        ss={s for r,s in v}
        return {"species":len(ss),"genera":len({s.split("_")[0] for s in ss}),"families":len({fam[s] for s in ss}),"species_region_rows":len(v)}
    regions={}
    for r in [*REG,"other"]:
        a=stats({(rr,s) for rr,s in rows if rr==r});b=stats({(rr,s) for rr,s in reduced if rr==r})
        regions[r]={"full":a,"excluded":b,"region_pass":bool(min(a["species"],b["species"])>=10 and min(a["genera"],b["genera"])>=5)}
    common=[r for r in REG if regions[r]["region_pass"]]
    a=stats({(r,s) for r,s in rows if r in common});b=stats({(r,s) for r,s in reduced if r in common})
    passed=len(common)>=4 and all(x["species"]>=40 and x["genera"]>=20 and x["families"]>=8 for x in (a,b))
    return {"regions":regions,"common_regions":common,"common_full":a,"common_excluded":b,"global_full":stats(rows),"global_excluded":stats(reduced),"pass":bool(passed)}

def one(d,names,excluded,fam,method_tags):
    u,f,v,groups=matched_rows(d,names)
    result={"records":len(d),"cells":len(d[CELL].drop_duplicates()),"species_all_bats":int(d.label.nunique()),"providers":int(d.provider.nunique()),"record_methods":d.method.value_counts().to_dict(),"methods":{}}
    eligible={}
    for tag in method_tags:
        methods=METHODS[tag]
        sel=lambda a:a if methods is None else a[a.method.isin(methods)]
        geo=species_stats(sel(f));mat=species_stats(sel(v),True)
        pass_geo={k for k,z in geo.items() if z["pass"]};pass_mat={k for k,z in mat.items() if z["pass"]}
        eligible[tag]=pass_mat
        g=sel(groups)
        assert pass_mat<=pass_geo
        result["methods"][tag]={"label_rows":len(sel(u)),"matched_focal_rows":len(sel(v)),"qualified_focal_strata":len(g),"geographic_upper_bound":gate(pass_geo,excluded,fam),
          "target_group_support":gate(pass_mat,excluded,fam),"species_support":[{"region":r,"species":s,"geographic":geo[r,s],"matched":mat.get((r,s),{"cells":0,"blocks_ge5":0,"providers":0,"pass":False})} for r,s in sorted(geo)]}
    if "acoustic" in eligible and "capture_specimen" in eligible:
        result["method_common_support"]=gate(eligible["acoustic"]&eligible["capture_specimen"],excluded,fam)
    return result

def selftest():
    rr=[]
    for s,cs in [("a_x",range(5)),("b_x",range(3,10)),("c_x",range(2))]:
        for c in cs:rr.append(("Africa","d",2020,0,0,"acoustic",c,0,s))
    d=pd.DataFrame(rr,columns=GC+CELL+["label"])
    u,f,v,k=matched_rows(d,{"a_x","b_x"})
    # a has reference cells 0,1,3,...9 (c not in trait roster, but in background).
    # exclusive a cells only 2; total 10, reference 9.
    assert int(k.loc[k.label=="a_x","reference"].iloc[0])==9
    assert int(k.loc[k.label=="b_x","reference"].iloc[0])==5
    same=pd.DataFrame([("Africa","d",2020,0,0,"capture",c,0,s) for c in range(5) for s in ("a_x","b_x")],columns=GC+CELL+["label"])
    assert matched_rows(same,{"a_x","b_x"})[3].empty
    cross=same.copy();cross.loc[cross.label=="b_x","method"]="acoustic"
    assert matched_rows(cross,{"a_x","b_x"})[3].empty
    print("V54A_SELFTEST_PASS",flush=True)

def main():
    o={"status":"START","contract":"23bebe07b9b6870d0596558fe10beb28e4410bc6","scope":"worldwide fixed occurrence support only; no habitat or ecological scores"}
    save(o)
    try:
        selftest()
        names,excluded,fam=roster(o)
        o["status"]="SOURCE";save(o)
        d=prepare(extract(o),o)
        o["status"]="SUPPORT_CENSUS";save(o)
        o["scenarios"]={}
        for tag,sel,methods in [
            ("primary_1000m",d.period.eq("primary"),list(METHODS)),
            ("primary_500m",d.period.eq("primary")&(d.unc<=500),["all","known","acoustic","capture_specimen"]),
            ("post_1000m",d.period.eq("post"),["all","known","acoustic","capture_specimen"])]:
            o["scenarios"][tag]=one(d.loc[sel],names,excluded,fam,methods)
            o["status"]="CENSUS_"+tag;save(o)
        z=o["scenarios"]["primary_1000m"]
        o["primary_support_pass"]=z["methods"]["all"]["target_group_support"]["pass"]
        o["method_common_support_pass"]=z["method_common_support"]["pass"]
        o["status"]="PRE_ENVIRONMENT_SUPPORT_PASS" if o["primary_support_pass"] else "PRE_ENVIRONMENT_SUPPORT_STOP"
        save(o)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="SOURCE_OR_SCHEMA_STOP";o["error_type"]=type(e).__name__
        if isinstance(e,(AssertionError,ValueError)):o["validation"]=str(e)[:200]
        save(o);raise
if __name__=="__main__":main()

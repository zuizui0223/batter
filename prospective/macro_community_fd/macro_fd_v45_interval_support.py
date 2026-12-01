"""V45: explicit date interval admission audit; no model or raw exports."""
import hashlib,itertools,json,sys
from pathlib import Path
from urllib.parse import quote
import duckdb,requests
import numpy as np,pandas as pd
from pyproj import Transformer
ROOT=Path(__file__).resolve().parent
OUT=Path("v45_interval_support.json")
INV=Path("fixed/object_inventory.json")
PIN="14692b344c86a9f392f987924921d2c4cc723483a1669d808192d5003b0a3fae"
BASE="https://gbif-public-data.s3.us-east-1.amazonaws.com/"
REG={
 "Europe":{"countries":"AD AL AT BE BA BG BY HR CZ DK EE FI FR DE GR HU IE IT LV LI LT LU MT MD MC ME NL MK NO PL PT RO SM RS SK SI ES SE CH UA GB VA".split(),"bbox":(-12,35,32,71),"replay":219960},
 "North_America":{"countries":["US","CA","MX"],"bbox":(-130,15,-60,51.6),"replay":5514},
 "East_Asia":{"countries":["CN","JP","MN","KP","KR","TW"],"bbox":(73,15,146,51.6),"replay":389}}
PER=("original","interval_same_year","interval_multiyear","interval_boundary")
K=["cx","cy"]
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V45_STAGE="+o["status"],flush=True)
def lit(x):return "'"+str(x).replace("'","''")+"'"
def extract(o):
    assert hashlib.sha256(INV.read_bytes()).hexdigest()==PIN
    objects=json.loads(INV.read_text());assert len(objects)==8 and sum(a["size"] for a in objects)==9077637625
    urls=[]
    for a in objects:
        u=BASE+quote(a["key"],safe="/=");h=requests.head(u,timeout=(15,40));h.raise_for_status()
        assert int(h.headers["Content-Length"])==a["size"] and h.headers["ETag"].strip('"')==a["etag"].strip('"')
        urls.append(u)
    o["source"]={"doi":"10.15468/dl.8yrbe7","inventory_sha256":PIN,"verified_objects":len(urls)}
    con=duckdb.connect()
    con.execute("INSTALL httpfs; LOAD httpfs; SET threads=3; SET memory_limit='4GB'; SET preserve_insertion_order=false")
    source=lambda u:"read_parquet("+lit(u)+",hive_partitioning=false)"
    cols={r[0].lower():r[0] for r in con.execute("DESCRIBE SELECT * FROM "+source(urls[0])).fetchall()}
    req=["gbifid","species","specieskey","datasetkey","countrycode","order","decimallongitude","decimallatitude","eventdate","coordinateuncertaintyinmeters","occurrencestatus","basisofrecord","hasgeospatialissues","license","eventid","samplingprotocol","occurrenceremarks","behavior","establishmentmeans"]
    assert set(req)<=set(cols)
    C=lambda s:'"'+cols[s]+'"'
    date="TRY_CAST("+C("eventdate")+" AS DATE)"
    rr={}
    for r,a in REG.items():
        l,b,h,t=a["bbox"];rr[r]=f"({C('countrycode')} IN ({','.join(map(lit,a['countries']))}) AND {C('decimallongitude')} BETWEEN {l} AND {h} AND {C('decimallatitude')} BETWEEN {b} AND {t})"
    # Exact full calendar endpoints only; no filling partial dates.
    endpoint=r"[0-9]{4}-[0-9]{2}-[0-9]{2}(T[0-9]{2}:[0-9]{2}(:[0-9]{2}([.][0-9]+)?)?(Z|[+-][0-9]{2}:[0-9]{2})?)?"
    ed=C("eventdate")
    a=f"split_part({ed},'/',1)";b=f"split_part({ed},'/',2)"
    lo=f"TRY_CAST(substr({a},1,10) AS DATE)";hi=f"TRY_CAST(substr({b},1,10) AS DATE)"
    ats=f"TRY_CAST({a} AS TIMESTAMPTZ)";bts=f"TRY_CAST({b} AS TIMESTAMPTZ)"
    ordered=f"(regexp_full_match({ed},{lit(endpoint+'/'+endpoint)}) AND {lo} IS NOT NULL AND {hi} IS NOT NULL AND {ats} IS NOT NULL AND {bts} IS NOT NULL AND {lo}<={hi} AND {ats}<={bts})"
    start="DATE '2019-04-17'";end="DATE '2023-03-16'"
    original=f"({date} BETWEEN {start} AND {end})"
    extra=f"(NOT coalesce({original},false) AND {ordered})"
    inside=f"({lo}>={start} AND {hi}<={end})"
    intersect=f"({lo}<={end} AND {hi}>={start})"
    pp={"original":original,"interval_same_year":f"({extra} AND {inside} AND year({lo})=year({hi}))",
        "interval_multiyear":f"({extra} AND {inside} AND year({lo})<>year({hi}))",
        "interval_boundary":f"({extra} AND {intersect} AND NOT {inside})"}
    year_expr=f"CASE WHEN {original} THEN year({date}) WHEN {pp['interval_same_year']} THEN year({lo}) ELSE NULL END"
    o["date_rules"]={"endpoint_regex":endpoint,"ordered_interval":ordered,"categories":pp,"year_assignment":year_expr}
    case=lambda d:"CASE "+" ".join("WHEN "+v+" THEN "+lit(k) for k,v in d.items())+" END"
    common=[C("order")+"='Chiroptera'",C("coordinateuncertaintyinmeters")+" BETWEEN 0.000001 AND 500",
      "upper(replace(CAST("+C("occurrencestatus")+" AS VARCHAR),' ','')) IN ('PRESENT','DETECTED')",
      "upper(replace(CAST("+C("basisofrecord")+" AS VARCHAR),' ','_')) IN ('HUMAN_OBSERVATION','MACHINE_OBSERVATION','OBSERVATION')",
      "TRY_CAST("+C("hasgeospatialissues")+" AS BOOLEAN)=false",C("species")+" IS NOT NULL",C("specieskey")+" IS NOT NULL",C("gbifid")+" IS NOT NULL","("+" OR ".join(rr.values())+")","("+" OR ".join(pp.values())+")"]
    projection=[case(rr)+" AS region",case(pp)+" AS period",year_expr+" AS yr",f"coalesce({ordered},false) AS explicit_interval",C("decimallongitude")+" AS lon",C("decimallatitude")+" AS lat"]
    for k in ("gbifid","species","specieskey","datasetkey","license","eventid","samplingprotocol","occurrenceremarks","behavior","establishmentmeans"):
        projection.append("CAST("+C(k)+" AS VARCHAR) AS "+k)
    o["sql_filters"]=common;o["partitions"]=[]
    o["duckdb_version"]=duckdb.__version__
    checkpoint=Path("fixed/checkpoint.json")
    assert hashlib.sha256(checkpoint.read_bytes()).hexdigest()=="0071a731cd65bf68db09d514a9107572e16b738ccfc52d9b4edb908ca56293b9"
    original=json.loads(checkpoint.read_text())
    assert len(original)==8 and sum(a["rows"] for a in original)==219960
    frames=[]
    for i,url in enumerate(urls):
        d=con.execute("SELECT "+",".join(projection)+" FROM "+source(url)+" WHERE "+" AND ".join(common)).df()
        a=original[i];assert a["object"]==objects[i]["key"]
        p=Path("fixed/subsets")/a["file"]
        with p.open("rb") as z:assert hashlib.file_digest(z,"sha256").hexdigest()==a["sha256"]
        old_ids=set(con.execute("SELECT CAST(gbifid AS VARCHAR) AS gid FROM read_parquet("+lit(str(p))+", hive_partitioning=false)").fetchnumpy()["gid"].tolist())
        current_ids=set(d.loc[(d.region=="Europe")&(d.period=="original"),"gbifid"])
        assert len(old_ids)==a["rows"]
        part_counts={r:{p:int(((d.region==r)&(d.period==p)).sum()) for p in PER} for r in REG}
        rec={"index":i,"rows":len(d),"region_period_counts":part_counts,
             "original_europe_reference":len(old_ids),"original_europe_replayed":len(current_ids),
             "missing_original_ids":len(old_ids-current_ids),"extra_original_ids":len(current_ids-old_ids)}
        o["partitions"].append(rec)
        print("V45_PART_REPLAY="+json.dumps(rec,allow_nan=False),flush=True)
        o["status"]="EXTRACT_"+str(i+1);save(o)
        frames.append(d)
        assert sum(len(a) for a in frames)<=3000000,"extraction row cap"
    con.close()
    d=pd.concat(frames,ignore_index=True);del frames
    assert d.gbifid.notna().all() and d.gbifid.nunique()==len(d)
    o["raw_replay"]={r:{"expected":a["replay"],"observed":int(((d.region==r)&(d.period=="original")).sum())} for r,a in REG.items()}
    o["europe_original_id_replay"]={"missing":sum(a["missing_original_ids"] for a in o["partitions"]),"extra":sum(a["extra_original_ids"] for a in o["partitions"])}
    print("V45_REPLAY="+json.dumps({"counts":o["raw_replay"],"ids":o["europe_original_id_replay"]},allow_nan=False),flush=True)
    save(o)
    assert all(a["expected"]==a["observed"] for a in o["raw_replay"].values()),"original regional count mismatch"
    assert all(a==0 for a in o["europe_original_id_replay"].values()),"original European ID set mismatch"
    def norm(k):return d[k].fillna("").astype(str).str.strip().str.lower()
    txt=norm("samplingprotocol")+" "+norm("occurrenceremarks")+" "+norm("behavior")
    d["captive"]=txt.str.contains(r"\b(captive|captivity|zoo specimen|in captivity|rehabilitation|animal rescue)\b",regex=True)|norm("establishmentmeans").str.contains(r"captive|cultivated|managed",regex=True)
    d["roost"]=txt.str.contains(r"\b(roost|roosting|roost count|hibernaculum|hibernation|winter census|maternity colony|emergence count|cave count|bat box check|bat box inspection)\b",regex=True)
    d["acoustic"]=txt.str.contains(r"\b(acoustic|ultrasound|ultrasonic|echolocation|bat detector|sound recording|audio|bat pass|bat passes|passive acoustic)\b",regex=True)
    d["capture"]=txt.str.contains(r"\b(mist net|mist-net|harp trap|captured|capture|ringing|banding|hand net)\b",regex=True)
    for k in ("eventid","samplingprotocol"):
        d[k+"_present"]=~norm(k).isin(["","na","n/a","null","unknown","not recorded","not available","none"])
    orig=d[(d.region=="Europe")&(d.period=="original")]
    assert int(orig.roost.sum())==684 and int(orig.captive.sum())==0
    o["europe_flag_replay"]={"roost":684,"captive":0}
    d["label"]=d.species.str.strip().str.replace(r"\s+"," ",regex=True).str.casefold()
    d["provider"]=d.datasetkey.fillna("").astype(str)
    p=Transformer.from_crs(4326,6933,always_xy=True);i=Transformer.from_crs(6933,4326,always_xy=True)
    x,y=p.transform(d.lon.to_numpy(),d.lat.to_numpy());assert np.isfinite(x).all() and np.isfinite(y).all()
    d["cx"]=np.floor(x/1000).astype(int);d["cy"]=np.floor(y/1000).astype(int);d["bx"]=d.cx//200;d["by"]=d.cy//200
    lo=i.transform(np.zeros(len(d)),d.cy.to_numpy()*1000)[1];hi=i.transform(np.zeros(len(d)),(d.cy.to_numpy()+1)*1000)[1]
    d["domain"]=np.where((lo>=-51.6)&(hi<=51.6),"gedi",np.where(lo>=51.6,"icesat_north","boundary"))
    return d.drop(columns=["gbifid","lon","lat","eventid","samplingprotocol","occurrenceremarks","behavior","establishmentmeans"])
def census(d):
    live=d[["label",*K,"bx","by"]].drop_duplicates()
    c=live.groupby(["label","bx","by"]).size()
    rows=[]
    for s,z in live.groupby("label",sort=True):
        n=len(z);nb=int((c.loc[s]>=5).sum())
        rows.append({"species":s,"cells":n,"blocks_ge5":nb,"pass":bool(n>=30 and nb>=4)})
    elig={a["species"] for a in rows if a["pass"]}
    f=d[d.label.isin(elig)].drop_duplicates(["label",*K,"provider","yr","bx","by"])
    groups=0;pairs=0;strata=0
    for _,z in f.groupby(["provider","yr","bx","by"],sort=False):
        by={s:set(map(tuple,a[K].to_numpy(int))) for s,a in z.groupby("label")}
        seen=False
        for s,t in itertools.combinations(sorted(by),2):
            n=len(by[s])*len(by[t])-len(by[s]&by[t])
            if n>0:groups+=1;pairs+=min(n,128);seen=True
        strata+=int(seen)
    return {"records":len(d),"species":int(d.label.nunique()),"species_cells":len(live),"cells":len(d[K].drop_duplicates()),"providers":int(d.provider.nunique()),"blocks":len(d[["bx","by"]].drop_duplicates()),"geographic_eligible_species":len(elig),"eligible_multi_species_strata":strata,"eligible_pair_groups":groups,"eligible_capped_pairs":pairs,"species_support":rows}
def main():
    o={"status":"START","scope":"date-interval completeness audit; original gate unchanged; no ecological fit","regions":{}}
    save(o)
    try:
        d=extract(o);o["status"]="CENSUS";save(o)
        for r in REG:
            a=d[d.region==r].copy()
            old=a[a.period=="original"]
            cand=a[a.period=="interval_same_year"]
            assert old.yr.notna().all() and cand.yr.notna().all()
            assert cand.explicit_interval.all()
            union=a[a.period.isin(["original","interval_same_year"])].copy()
            names=union.groupby("label").specieskey.nunique();keys=union.groupby("specieskey").label.nunique()
            ok=union.label.str.fullmatch(r"[a-z-]+ [a-z-]+")&union.label.isin(names[names==1].index)&union.specieskey.isin(keys[keys==1].index)
            ok&=union.provider.ne("")&union.license.isin(["CC_BY_4_0","CC0_1_0","CC_BY_NC_4_0"])&~(union.roost|union.captive)
            union["screened"]=ok
            original_providers=set(old.provider)-{""}
            rec={"raw_categories":{k:int((a.period==k).sum()) for k in PER},
                 "original_explicit_interval_records":int(old.explicit_interval.sum()),
                 "nonadmitted_interval_records":int(a.period.isin(["interval_multiyear","interval_boundary"]).sum()),
                 "candidate_new_provider_records":int((~cand.provider.isin(original_providers)).sum()),
                 "candidate_new_providers":len(set(cand.provider)-original_providers-{""}),
                 "candidate_shared_providers":len(set(cand.provider)&original_providers),
                 "cohorts":{}}
            o["regions"][r]=rec
            for p in ("original","interval_same_year","union"):
                z=union if p=="union" else union[union.period==p]
                s=z[z.screened]
                out={"raw_records":len(z),"screened_records":len(s),"flags":{k:int(z[k].sum()) for k in ("roost","captive","acoustic","capture","eventid_present","samplingprotocol_present")},"domains":{}}
                rec["cohorts"][p]=out
                for domain in ("all","gedi","icesat_north","boundary"):
                    ss=s if domain=="all" else s[s.domain==domain]
                    out["domains"][domain]=census(ss)
            for domain,z in rec["cohorts"]["union"]["domains"].items():
                orig={v["species"] for v in rec["cohorts"]["original"]["domains"][domain]["species_support"] if v["pass"]}
                now={v["species"] for v in z["species_support"] if v["pass"]}
                assert orig<=now
                z["new_eligible_species"]=sorted(now-orig)
                z["new_eligible_taxa"]=len(now-orig)
            o["status"]="CENSUS_"+r;save(o)
        o["status"]="COMPLETE";save(o)
        def slim(x):
            if isinstance(x,dict):return {k:slim(v) for k,v in x.items() if k!="species_support"}
            return x
        print("V45_RESULT="+json.dumps(slim(o),allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()

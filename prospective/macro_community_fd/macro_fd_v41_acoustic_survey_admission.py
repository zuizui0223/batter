"""V41 public independent acoustic sources; schema and trait matching only."""
from pathlib import Path
import hashlib,io,json,os,re,tarfile,zipfile
import numpy as np,pandas as pd,requests
import macro_fd_v38_biotime_admission as b
OUT=Path("macro_fd_v41_result.json")
TMP=Path("v41_inputs")
CAP=100*1024**2
MAXTAB=80*1024**2
EXT={".csv",".tsv",".txt",".xlsx",".xls"}
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V41_STAGE",o["status"],flush=True)
def key(s):return re.sub(r"[^a-z0-9]","",str(s).casefold())
def valid_name(x):
    s=b.norm(x)
    return bool(re.fullmatch(r"[a-z][a-z-]+_[a-z][a-z-]+",s) and s.split("_")[-1] not in {"sp","spp","cf","aff","group","complex","unknown","indet"})
def brief(d,joint,joint2):
    o={"rows":len(d),"columns":[str(c) for c in d.columns],"column_count":len(d.columns)}
    # No coordinates, raw sites, identifiers or dates exported.
    groups={"site":{"site","siteid","sitename","location","locationid","point","pointid","station","stationid","plot","plotid","samplingpoint","samplingstation","detector","detectorid","recorder","recorderid","idsite","idsito","sito","codsito"},
            "date":{"date","samplingdate","recordingdate","night","nightdate","datetime","recordingdatetime","timestamp","year","month","day","julian","julianday","session","survey","surveyid","visit","visitid","data","anno","dataora"},
            "effort":{"effort","nights","recordingnights","samplingnights","duration","recordingduration","recordinghours","hours","efforthours","minutes","recordingminutes","exposure","starttime","endtime"},
            "treatment":{"treatment","habitat","habitatclass","management","foresttype","landuse","habitat_type"},
            "species":{"species","spp","specie","speciesname","scientificname","scientificnameaccepted","taxon","taxonname","binomial","speciesid","speciescode","label","taxa","speciesgroup","speciesorgroup","classification","identifiedspecies","manualspecies","manualid","acceptedname"},
            "positive":{"presence","absence","presenceabsence","pa","occurrence","detection","detections","positive","activity","passes","batpasses","count","abundance","npasses","n","probability","prob","confidence"},
            "coordinate":{"latitude","longitude","lat","lon","x","y","easting","northing"}}
    o["candidate_fields"]={k:[str(c) for c in d if key(c) in {key(x) for x in v}] for k,v in groups.items()}
    o["unique_counts"]={str(c):int(d[c].astype(str).str.strip().replace("",np.nan).nunique()) for k in ("site","date","effort","treatment","positive") for c in o["candidate_fields"][k]}
    # Exact binomials only; report short categorical label vocabulary (not other fields).
    names={}
    for c in o["candidate_fields"]["species"]:
        z=d[c].astype(str).str.strip()
        labs=sorted(set(z)-{"","nan","None"})
        ex={b.norm(n) for n in labs if valid_name(n)}
        names[c]={"nonempty_labels":len(labs),"exact_binomial_labels":len(ex),"joint_four":len(ex&joint),"wing_acoustic":len(ex&joint2),"matched_names":sorted(ex&joint),"unmatched_exact_names":sorted(ex-joint)}
        if len(labs)<=100 and all(len(x)<=90 for x in labs):names[c]["source_taxon_labels"]=labs
    # Species columns may instead be matrix headers.
    header={b.norm(c) for c in d if valid_name(c)}
    o["name_fields"]=names
    o["exact_binomial_headers"]={"count":len(header),"joint_four":len(header&joint),"wing_acoustic":len(header&joint2),"matched_names":sorted(header&joint)}
    # Schema-only: exact binary candidate columns can be identified without assuming they are presence.
    o["binary_columns"]=[str(c) for c in d if len(d)>0 and set(d[c].astype(str).str.strip().unique())<={"0","1","0.0","1.0",""}][:150]
    return o
def tab(raw,name,joint,joint2):
    ext=Path(name).suffix.lower()
    if ext in (".xlsx",".xls"):
        f=pd.ExcelFile(io.BytesIO(raw));return {str(s):brief(f.parse(s,dtype=str,keep_default_na=False),joint,joint2) for s in f.sheet_names}
    for enc in ("utf-8-sig","cp1252"):
        for sep in (",",";","\t"):
            try:
                d=pd.read_csv(io.BytesIO(raw),sep=sep,encoding=enc,dtype=str,keep_default_na=False,low_memory=False)
                if len(d.columns)>1:return {"table":brief(d,joint,joint2),"delimiter":repr(sep),"encoding":enc}
            except (UnicodeDecodeError,pd.errors.ParserError,ValueError):pass
    return {"status":"NOT_TABULAR"}
def inspect(raw,name,joint,joint2):
    if len(raw)>MAXTAB:return {"status":"TABLE_CAP"}
    ext=Path(name).suffix.lower()
    if ext in EXT:
        return tab(raw,name,joint,joint2)
    if ext in {".r",".rmd",".md"}:
        txt=raw.decode("utf-8",errors="replace")
        return {"documentation_flags":{s:bool(re.search(s,txt,re.I)) for s in ["presence","absence","survey","effort","manual","confidence","acoustic","treatment","species","night","sampling"]}}
    return {"status":"NOT_INSPECTED"}
def members(p,joint,joint2):
    if zipfile.is_zipfile(p):
        with zipfile.ZipFile(p) as z:
            if "[Content_Types].xml" in z.namelist() and "xl/workbook.xml" in z.namelist():
                assert z.testzip() is None and sum(v.file_size for v in z.infolist())<=300*1024**2
                return {"actual_format":"xlsx","file":tab(p.read_bytes(),"source.xlsx",joint,joint2)}
            m=[v for v in z.infolist() if not v.is_dir()]
            assert len(m)<=2500 and sum(x.file_size for x in m)<=300*1024**2
            assert z.testzip() is None
            return inspect_list([(v.filename,v.file_size,lambda v=v:z.read(v)) for v in m],joint,joint2)
    if tarfile.is_tarfile(p):
        with tarfile.open(p,"r:*") as z:
            m=[v for v in z.getmembers() if v.isfile()]
            assert len(m)<=2500 and sum(x.size for x in m)<=300*1024**2
            return inspect_list([(v.name,v.size,lambda v=v:z.extractfile(v).read()) for v in m],joint,joint2)
    return {"file":inspect(p.read_bytes(),p.name,joint,joint2)}
def inspect_list(m,joint,joint2):
    result={"members":len(m),"extensions":{},"tables":{}}
    from collections import Counter
    result["extensions"]=dict(Counter(Path(n).suffix.lower() for n,_,_ in m))
    # Scope: inspect bounded table set; if many small repeated per-site files,
    # census first 20 deterministically and report incomplete inspection.
    cand=sorted([(n,s,read) for n,s,read in m if Path(n).suffix.lower() in EXT|{".r",".rmd",".md"} and s<=MAXTAB],key=lambda x:x[0])
    result["candidate_members"]=len(cand);result["inspected_members"]=min(60,len(cand))
    for n,s,read in cand[:60]:
        try:result["tables"][n]=inspect(read(),n,joint,joint2)
        except Exception as e:result["tables"][n]={"status":"TABLE_STOP","error_type":type(e).__name__}
    return result
def catalog(provider,record,rec):
    url=f"https://api.figshare.com/v2/articles/{record}" if provider=="figshare" else f"https://zenodo.org/api/records/{record}"
    p=TMP/f"{provider}_{record}.json";r={};rec["catalog_receipt"]=r
    b.public_get(url,p,4*1024**2,r);j=json.loads(p.read_text());assert int(j["id"])==record
    if provider=="figshare":
        assert j["doi"].startswith("10.6084/m9.figshare."+str(record))
        rec["doi"]=j["doi"];rec["title"]=j["title"];rec["license"]=j.get("license");rec["version"]=j.get("version")
        return [{"name":v["name"],"size":int(v["size"]),"md5":v.get("computed_md5") or v.get("supplied_md5"),"url":v.get("downloadUrl") or v.get("download_url"),"id":v["id"]} for v in j["files"]]
    assert j["doi"]=="10.5281/zenodo."+str(record)
    rec["doi"]=j["doi"];rec["title"]=j["metadata"]["title"];rec["license"]=j["metadata"].get("license");rec["version"]=j["metadata"].get("version")
    return [{"name":v["key"],"size":int(v["size"]),"md5":v["checksum"].removeprefix("md5:"),"url":v["links"].get("content") or v["links"].get("self")} for v in j["files"]]
def go(o,label,provider,record,joint,joint2):
    rec={"provider":provider,"record":record,"status":"START","files":{}};o["sources"][label]=rec
    try:
        files=catalog(provider,record,rec)
        rec["inventory"]=[{k:v for k,v in f.items() if k!="url"} for f in files]
        rem=CAP
        for i,f in enumerate(files):
            n=f["name"];ext=Path(n).suffix.lower();r={};rec["files"][n]=r
            if ext not in EXT|{".zip",".tar",".gz",".r",".rmd",".md",".rds",".rdata"} or f["size"]>rem:
                r["status"]="NOT_WITHIN_SCOPE_OR_BUDGET";continue
            try:
                assert f["md5"] and re.fullmatch("[a-fA-F0-9]{32}",f["md5"])
                if label=="cansiglio" and n=="Databats_Cansiglio.csv":assert f["md5"]=="76b954fd896ad182aa5a9b97516b6535"
                p=TMP/(f"{label}_{i}_"+Path(n).name)
                assert f["url"] and f["url"].startswith("https://")
                b.public_get(f["url"],p,rem,r,f["size"],f["md5"])
                rem-=f["size"]
                r["inspection"]=members(p,joint,joint2);r["status"]="VERIFIED";p.unlink()
            except Exception as e:
                r["status"]="FILE_STOP";r["error_type"]=type(e).__name__
                if isinstance(e,(ValueError,AssertionError)):r["validation"]=str(e)[:120]
            save(o)
        rec["status"]="COMPLETE_SCHEMA_CENSUS" if any(r.get("status")=="VERIFIED" for r in rec["files"].values()) else "SOURCE_STOP"
    except Exception as e:
        rec["status"]="STOP";rec["error_type"]=type(e).__name__
        if isinstance(e,(ValueError,AssertionError)):rec["validation"]=str(e)[:120]
    print("V41_SOURCE",label,json.dumps(rec,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
    save(o)
def main():
    o={"status":"START","stage":"V41 public acoustic survey admission","sources":{},"limits":["schema and fixed roster match only","no ecological scores","no raw records or coordinates exported"]}
    TMP.mkdir(exist_ok=True);b.TMP=TMP
    try:
        joint,ranges=b.roster(o)
        rec={};p=TMP/"v34.zip"
        b.public_get("https://api.github.com/repos/zuizui0223/batter/actions/artifacts/15311020232/zip",p,2*1024**2,rec,26475,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"})
        assert rec["sha256"]=="94098899d8cacb670adcf5256616cb291a513dea6702f58633e25ac806042143"
        with zipfile.ZipFile(p) as z:
            assert z.testzip() is None
            raw=z.read("macro_fd_v34_result.json")
        assert b.digest(raw)=="2db3810d9e323f62e6b5e2a384b1fb6ffe3711785ab6bef534cf9fff8c2b02f1"
        joint2=set(json.loads(raw)["roster"]["joint_names"]);assert len(joint2)==161 and joint<=joint2
        o["wing_acoustic_roster"]=rec
        for label,provider,record in [("torino","figshare",30764177),("cansiglio","zenodo",21808015),("ding_urban","zenodo",19216373)]:
            o["status"]="AUDIT_"+label;save(o);go(o,label,provider,record,joint,joint2)
        o["status"]="COMPLETE_SOURCE_AUDIT";save(o)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
        if isinstance(e,(ValueError,AssertionError)):o["validation"]=str(e)[:150]
        save(o);raise
if __name__=="__main__":main()

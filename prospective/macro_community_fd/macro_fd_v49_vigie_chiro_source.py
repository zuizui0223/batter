"""V49: national acoustic source admission; bounded public requests, aggregate output only."""
import csv,hashlib,io,json,re,zipfile
from collections import Counter
from datetime import date,datetime
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urljoin,urlsplit
import xml.etree.ElementTree as ET
import duckdb
import numpy as np
import requests
from pyproj import Transformer
OUT=Path("v49_vigie_chiro_source.json")
KEY="82239c10-7292-414d-8ce9-37e2b6f96a01"
DOI="10.15468/qnwnfo"
BASE="https://api.gbif.org/v1"
ENDPOINT="https://apt-inpn.gbif.fr/dataset/4A9DDA1F-B8FE-3E13-E053-2614A8C02B7C"
FIELDS=("occurrenceID","eventID","parentEventID","eventDate","eventTime","samplingProtocol","samplingEffort","sampleSizeValue","sampleSizeUnit","individualCount","organismQuantity","organismQuantityType","occurrenceStatus","basisOfRecord","scientificName","species","speciesKey","taxonRank","order","decimalLatitude","decimalLongitude","coordinateUncertaintyInMeters","dataGeneralizations","informationWithheld","identificationQualifier")
s=requests.Session();s.headers["User-Agent"]="batter-national-source-audit/1.0"
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V49_STAGE="+o["status"],flush=True)
def get(url,cap=5*1024**2,params=None):
    rec={"url":url}
    with s.get(url,params=params,stream=True,timeout=(20,60)) as r:
        rec.update(http=r.status_code,content_type=r.headers.get("Content-Type",""),final_host=urlsplit(r.url).hostname)
        if r.status_code!=200:return None,rec
        v=bytearray()
        for a in r.iter_content(65536):
            v.extend(a)
            if len(v)>cap:
                rec.update(status="BYTE_CAP_STOP",bytes_read=len(v));return None,rec
        b=bytes(v);rec.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
        if not b:return None,rec
        return b,rec
def original(o):
    root=Path("fixed");ck=root/"checkpoint.json"
    assert hashlib.sha256(ck.read_bytes()).hexdigest()=="0071a731cd65bf68db09d514a9107572e16b738ccfc52d9b4edb908ca56293b9"
    parts=json.loads(ck.read_text());assert len(parts)==8 and sum(a["rows"] for a in parts)==219960
    files=[]
    for a in parts:
        p=root/"subsets"/a["file"]
        with p.open("rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==a["sha256"]
        files.append(str(p))
    c=duckdb.connect()
    src="read_parquet(?,hive_partitioning=false)"
    assert c.execute("SELECT count(*) FROM "+src,[files]).fetchone()[0]==219960
    cols={r[0].lower():r[0] for r in c.execute("DESCRIBE SELECT * FROM "+src,[files]).fetchall()}
    required={"datasetkey","occurrenceid","species","decimallongitude","decimallatitude","eventdate"};assert required<=set(cols)
    C=lambda k:'"'+cols[k]+'"'
    q="SELECT "+",".join(C(k)+" AS "+k for k in ("occurrenceid","species","decimallongitude","decimallatitude","eventdate"))+" FROM "+src+" WHERE lower(CAST("+C("datasetkey")+" AS VARCHAR))=?"
    d=c.execute(q,[files,KEY]).fetchall();c.close()
    ids=[str(a[0]).strip() for a in d if a[0] is not None and str(a[0]).strip()]
    p=Transformer.from_crs(4326,6933,always_xy=True)
    cells=set()
    for _,name,lo,la,date in d:
        x,y=p.transform(lo,la)
        if np.isfinite([x,y]).all():cells.add((int(np.floor(x/1000)),int(np.floor(y/1000))))
    o["prior_snapshot"]={"original_records":219960,"dataset_records":len(d),"dataset_species":len({a[1] for a in d if a[1]}),"dataset_1km_cells":len(cells),"occurrence_id_nonmissing":len(ids),"unique_occurrence_ids":len(set(ids)),"same_provider_present":bool(d)}
    return set(ids),len(ids)==len(set(ids))==len(d)
def date_category(v):
    s=str(v).strip()
    start=date(2019,4,17);end=date(2023,3,16)
    def parse(a):
        if re.fullmatch(r"[0-9]{4}-[0-9]{2}-[0-9]{2}",a):return date.fromisoformat(a)
        if re.match(r"^[0-9]{4}-[0-9]{2}-[0-9]{2}T",a):return datetime.fromisoformat(a.replace("Z","+00:00")).date()
        raise ValueError("non-explicit date")
    try:
        if "/" in s:
            a,b=s.split("/");a=parse(a);b=parse(b)
            if a>b:return "invalid_interval"
            return "interval_inside_window" if start<=a<=b<=end else "interval_other"
        a=parse(s)
        return "single_inside_window" if start<=a<=end else "single_other"
    except (ValueError,OverflowError):return "other_or_invalid"
def field_stats(rows,fields):
    n=len(rows);out={}
    for k in fields:
        vals=[r.get(k) for r in rows]
        a=[str(v).strip() for v in vals if v is not None and str(v).strip()!=""]
        out[k]={"nonmissing":len(a),"distinct":len(set(a))}
        if k=="eventDate":out[k]["explicit_date_categories"]=dict(Counter(date_category(v) for v in a))
        if k in ("occurrenceStatus","basisOfRecord","taxonRank","order","sampleSizeUnit","organismQuantityType"):
            out[k]["categories"]={v:int(c) for v,c in Counter(a).most_common(30)}
        if k in ("individualCount","organismQuantity","sampleSizeValue","coordinateUncertaintyInMeters"):
            v=[]
            for z in a:
                try:
                    x=float(z)
                    if np.isfinite(x):v.append(x)
                except (ValueError,TypeError):pass
            out[k].update(numeric=len(v),zero=sum(x==0 for x in v),positive=sum(x>0 for x in v))
            if k=="coordinateUncertaintyInMeters":out[k]["positive_le500"]=sum(0<x<=500 for x in v)
    return {"rows":n,"fields":out}
class Links(HTMLParser):
    def __init__(self):super().__init__();self.urls=[]
    def handle_starttag(self,tag,attrs):
        if tag=="a":
            u=dict(attrs).get("href")
            if u:self.urls.append(u)
def safe_public_url(u):
    z=urlsplit(u)
    return z.scheme=="https" and not z.username and not z.password and (z.hostname=="apt-inpn.gbif.fr" or z.hostname=="api.gbif.org" or z.hostname=="www.gbif.org" or z.hostname=="gbif.org") and not re.search(r"(?i)(token|auth|password|signature|session)=",z.query)
def archive_audit(b,prior_ids,prior_unique):
    assert b.startswith(b"PK")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        files=z.infolist();assert sum(x.file_size for x in files)<=500*1024**2 and z.testzip() is None
        out={"members":[{"name":a.filename,"bytes":a.file_size} for a in files],"tables":[]}
        m=[a for a in files if Path(a.filename).name=="meta.xml"];assert len(m)==1
        root=ET.fromstring(z.read(m[0]));ns=lambda a:a.rsplit("}",1)[-1]
        for t in root:
            if ns(t.tag) not in ("core","extension"):continue
            paths=[v.text for p in t if ns(p.tag)=="files" for v in p if ns(v.tag)=="location"]
            assert len(paths)==1 and paths[0] in z.namelist()
            # Read only mapped Darwin Core fields. Archive rowType is not an interpreted survey design.
            mapping={};defaults={}
            for a in t:
                if ns(a.tag)!="field":continue
                term=a.attrib.get("term","").rsplit("/",1)[-1].rsplit("#",1)[-1]
                if term not in FIELDS:continue
                if "index" in a.attrib:mapping[term]=int(a.attrib["index"])
                elif "default" in a.attrib:defaults[term]=a.attrib["default"]
            tab={"type":ns(t.tag),"row_type":t.attrib.get("rowType"),"path":paths[0],"mapped_fields":sorted(set(mapping)|set(defaults)),"header_lines":int(t.attrib.get("ignoreHeaderLines",0))}
            delim=t.attrib.get("fieldsTerminatedBy","\\t").replace("\\t","\t")
            quote=t.attrib.get("fieldsEnclosedBy",'"')
            assert len(delim)==1 and len(quote)<=1
            counts=Counter();categories={k:Counter() for k in ("occurrenceStatus","taxonRank","order","basisOfRecord","sampleSizeUnit","organismQuantityType")}
            identifiers={k:set() for k in ("occurrenceID","eventID","parentEventID")}
            numeric={k:Counter() for k in ("coordinateUncertaintyInMeters","individualCount","sampleSizeValue","organismQuantity")}
            n=0;id_overlap=0;date_counts=Counter()
            with z.open(paths[0]) as f:
                reader=csv.reader(io.TextIOWrapper(f,encoding=t.attrib.get("encoding","UTF-8"),errors="strict",newline=""),delimiter=delim,quotechar=quote or None,quoting=csv.QUOTE_MINIMAL if quote else csv.QUOTE_NONE)
                for _ in range(tab["header_lines"]):next(reader,None)
                for row in reader:
                    n+=1
                    if n>2000000:raise ValueError("archive row cap")
                    if mapping:assert len(row)>max(mapping.values())
                    vals={**defaults,**{k:row[i] for k,i in mapping.items()}}
                    for k,v in vals.items():
                        v=str(v).strip()
                        if not v:continue
                        counts[k]+=1
                        if k=="eventDate":date_counts[date_category(v)]+=1
                        if k in categories:categories[k][v]+=1
                        if k in identifiers:identifiers[k].add(v)
                        if k=="occurrenceID" and v in prior_ids:id_overlap+=1
                        if k in numeric:
                            try:
                                x=float(v)
                                if not np.isfinite(x):continue
                                numeric[k]["finite"]+=1
                                numeric[k]["zero"]+=int(x==0)
                                numeric[k]["positive"]+=int(x>0)
                                if k=="coordinateUncertaintyInMeters":numeric[k]["positive_le500"]+=int(0<x<=500)
                            except ValueError:pass
            tab.update(rows=n,nonmissing=dict(counts),explicit_date_categories=dict(date_counts),distinct_identifiers={k:len(v) for k,v in identifiers.items()},categories={k:dict(v.most_common(30)) for k,v in categories.items()},numeric={k:dict(v) for k,v in numeric.items()})
            if counts["occurrenceID"]:
                unique=counts["occurrenceID"]==len(identifiers["occurrenceID"])
                tab["exact_string_overlap_diagnostic"]={"overlapping_rows":id_overlap,"prior_ids_unique":prior_unique,"archive_ids_unique":unique,"namespace_equivalence_unverified":True}
            out["tables"].append(tab)
        return out
def main():
    o={"status":"START","scope":"national source/effort audit, no SDM or biological fit","dataset_key":KEY,"doi":DOI,"sources":{}}
    save(o)
    try:
        prior_ids,prior_unique=original(o)
        o["status"]="REGISTRY";save(o)
        raw,rec=get(BASE+"/dataset/"+KEY);o["sources"]["registry"]=rec
        if raw is None:raise RuntimeError("registry unavailable")
        d=json.loads(raw);assert d["key"]==KEY and str(d.get("doi","")).casefold()==DOI
        o["registry"]={"title":d.get("title"),"type":d.get("type"),"license":d.get("license"),"endpoints":[{"type":x.get("type"),"url":x.get("url")} for x in d.get("endpoints",[]) if safe_public_url(str(x.get("url","")))]}
        o["status"]="PUBLIC_SEARCH";save(o)
        common={"datasetKey":KEY,"limit":0}
        chi={**common,"taxonKey":734}
        filters={**chi,"eventDate":"2019-04-17,2023-03-16","hasCoordinate":"true","hasGeospatialIssue":"false","coordinateUncertaintyInMeters":"0.000001,500","occurrenceStatus":"PRESENT","country":"FR","geometry":"POLYGON((-12 35,32 35,32 71,-12 71,-12 35))","basisOfRecord":["HUMAN_OBSERVATION","MACHINE_OBSERVATION","OBSERVATION"]}
        o["search"]={}
        for k,q in (("all",common),("chiroptera",chi),("original_window_precision",filters),("chiroptera_witness",{**chi,"limit":300})):
            try:
                b,r=get(BASE+"/occurrence/search",params=q);rec={"query":q,**r}
                if b is not None:
                    j=json.loads(b);rec["count"]=int(j["count"])
                    if k=="chiroptera_witness":
                        rows=j.get("results",[]);assert len(rows)<=300
                        rec["sample"]=field_stats(rows,FIELDS)
                        rec["sample_field_names"]=sorted({x for a in rows for x in a})
                o["search"][k]=rec
            except Exception as e:o["search"][k]={"status":"STOP","error_type":type(e).__name__}
        save(o)
        o["status"]="ARCHIVE_DISCOVERY";save(o)
        links=[ENDPOINT]+[x["url"] for x in o["registry"]["endpoints"] if x["type"]=="DWC_ARCHIVE"]
        direct=[];o["archive_discovery"]=[]
        for url in dict.fromkeys(links):
            try:
                b,rec=get(url,100*1024**2)
                if b and b.startswith(b"PK"):
                    o["archive"]=archive_audit(b,prior_ids,prior_unique);o["archive_receipt"]=rec;break
                if b and "html" in rec.get("content_type","").lower():
                    parser=Links();parser.feed(b.decode("utf-8",errors="replace"))
                    candidates=[urljoin(url,u) for u in parser.urls if re.search(r"(?i)(archive\.do|\.zip(?:$|\?)|dwca|darwincore)",u)]
                    direct.extend(u for u in candidates if safe_public_url(u))
                    rec["public_archive_links"]=len(set(u for u in candidates if safe_public_url(u)))
                o["archive_discovery"].append(rec)
            except Exception as e:o["archive_discovery"].append({"url":url,"status":"STOP","error_type":type(e).__name__})
        if "archive" not in o:
            for url in list(dict.fromkeys(direct))[:3]:
                try:
                    b,rec=get(url,100*1024**2);o["archive_discovery"].append(rec)
                    if b and b.startswith(b"PK"):
                        o["archive"]=archive_audit(b,prior_ids,prior_unique);o["archive_receipt"]=rec;break
                except Exception as e:o["archive_discovery"].append({"url":url,"status":"STOP","error_type":type(e).__name__})
        o["status"]="COMPLETE_SOURCE_AUDIT";o["effort_admitted"]=False
        o["decision"]="Public occurrence export and schema are not automatically full detector-night effort. Require documented survey-unit table, actual effort and taxonomic detection history before biological fit."
        save(o)
        print("V49_RESULT="+json.dumps(o,allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()

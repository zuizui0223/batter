"""V56: original event archives and observation-method support; no ecological outcome."""
import collections as C
import csv
import datetime as dt
import hashlib, io, json, math, os, re, tempfile, zipfile
from pathlib import Path, PurePosixPath
from urllib.parse import urlsplit, urlunsplit
import xml.etree.ElementTree as ET
import requests
import numpy as np
from pyproj import Transformer
from macro_fd_v51a_polygon_source import pinned_json, norm

OUT=Path("macro_fd_v56_result.json")
CONTRACT="2deaa6e09bd4c80db6d17338df6bd356fda43f09"
SOURCES={
"b3ce45d1-52bf-4cc3-9b8c-45191a6301a2":"Portugal",
"95cd8fc7-a585-4f69-a6d2-38480e2f2676":"Portugal",
"ee4df7bb-706e-4ea3-9fdb-ce2ac20ee6f9":"Sao_Tome_Principe",
"05f4d2a6-5159-4395-bf6d-a4910f4edeca":"Magdalena",
"b7a3d274-a137-4695-8e16-37e374160118":"Magdalena",
"a5c98799-aed8-4ee1-9776-98f75475638d":"Portugal",
"b0e3c3c9-90ec-475c-82c7-f907bd9810ab":"Belarus"}
COLOMBIA=("05f4d2a6-5159-4395-bf6d-a4910f4edeca","b7a3d274-a137-4695-8e16-37e374160118")
MISSING={"","na","n/a","none","null","unknown","not recorded","not available","nan"}
ACOUSTIC=re.compile(r"\b(acoustic|acoustics|acústic\w*|acustic\w*|ultrasound|ultraso\w*|ultrasonic|ultrassom|echolocation|ecolocaliza\w*|bat detector|sound recording|audio|áudio|grabaci[oó]n|detector\w*)\b",re.I)
CAPTURE=re.compile(r"\b(mist[ -]?net\w*|harp trap\w*|captur\w*|red(?:es)? de niebla|redes de neblina|rede\w* de neblina|ringing|banding|hand net|anillamiento|anilhamento)\b",re.I)
PROJ=Transformer.from_crs(4326,6933,always_xy=True)
INV=Transformer.from_crs(6933,4326,always_xy=True)
MAX_TOTAL=600*1024**2

def save(o):
    OUT.write_text(json.dumps(o,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print("V56",o["status"],o.get("current_source",""),flush=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def present(x):return str(x or "").strip().casefold() not in MISSING
def number(s):
    try:v=float(s)
    except (TypeError,ValueError):return None
    return v if math.isfinite(v) else None
def local(s):return s.rsplit("}",1)[-1].rsplit("/",1)[-1].rsplit("#",1)[-1]
def esc(s):return s.replace(r"\t","\t").replace(r"\r","\r").replace(r"\n","\n")
def day(s):
    if not present(s):return None
    s=str(s).strip()
    if not re.fullmatch(r"\d{4}-\d{2}-\d{2}(?:T\d{2}:\d{2}[^/]*)?",s):return None
    try:return dt.date.fromisoformat(s[:10])
    except ValueError:return None
def method(p,basis=""):
    a=bool(ACOUSTIC.search(str(p or "")));c=bool(CAPTURE.search(str(p or "")))
    s=str(basis or "").strip().upper().replace(" ","_")=="PRESERVED_SPECIMEN"
    if a and (c or s):return "mixed"
    if s:return "specimen"
    if c:return "capture"
    if a:return "acoustic"
    return "unknown"
def cell_for(lon,lat):
    a,b=number(lon),number(lat)
    if a is None or b is None or not (-180<=a<=180 and -90<=b<=90) or (a==b==0):return None
    x,y=PROJ.transform(a,b)
    if not math.isfinite(x+y):return None
    cx,cy=math.floor(x/1000),math.floor(y/1000)
    lo=INV.transform(0,cy*1000)[1];hi=INV.transform(0,(cy+1)*1000)[1]
    return (cx,cy) if lo>=-51.6 and hi<=51.6 else None
def normalized_taxon(r):
    if str(r.get("taxonRank","")).strip().casefold()!="species":return None
    if present(r.get("genus")) and present(r.get("specificEpithet")):
        s=norm(r["genus"]+" "+r["specificEpithet"])
    else:s=norm(r.get("scientificName",""))
    return s if re.fullmatch(r"[a-z][a-z.-]*_[a-z][a-z.-]*",s) else None
def positive(r):
    st=str(r.get("occurrenceStatus","")).strip().casefold()
    n=number(r.get("individualCount"))
    if st in {"present","detected"}:return "explicit_positive"
    if st in {"absent","not detected","not_detected"}:return "explicit_absence"
    if not present(st) and n is not None and n>0:return "count_positive"
    return "unknown"
def roster():
    v=pinned_json(15311020232,"94098899d8cacb670adcf5256616cb291a513dea6702f58633e25ac806042143","macro_fd_v34_result.json","2db3810d9e323f62e6b5e2a384b1fb6ffe3711785ab6bef534cf9fff8c2b02f1")
    w=pinned_json(15391250147,"fd181a49fd0f117f7b5fed50301441d9016c383045d147cbb52040b02ddb3070","macro_fd_v50_result.json","939042f1b020351d678038eed2f76f34ec41ad98d834378d2860b55289b9f6fc")
    a=set(v["roster"]["joint_names"]);e=set(w["excluded_names"])
    assert len(a)==161 and e<=a
    return a,e

def schema(z,meta_name):
    root=ET.fromstring(z.read(meta_name))
    prefix=PurePosixPath(meta_name).parent
    rows=[]
    for x in root:
        kind=local(x.tag)
        if kind not in {"core","extension"}:continue
        fields={};defaults={};ids=[];paths=[]
        for y in x:
            k=local(y.tag)
            if k in {"id","coreid"}:ids.append((k,int(y.attrib["index"])))
            if k=="field":
                term=local(y.attrib["term"])
                idx=y.attrib.get("index")
                if idx is not None:
                    assert term not in fields or fields[term]==int(idx),"ambiguous field index"
                    fields[term]=int(idx)
                if "default" in y.attrib:defaults[term]=y.attrib["default"]
            if k=="files":
                paths.extend(str(prefix/PurePosixPath(t.text.strip())) for t in y if local(t.tag)=="location" and t.text)
        assert paths and all(p in z.namelist() and ".." not in PurePosixPath(p).parts for p in paths),"invalid archive member"
        s={"kind":kind,"rowType":local(x.attrib.get("rowType","")),"fields":fields,"defaults":defaults,"id_fields":ids,"paths":paths,
           "encoding":x.attrib.get("encoding","UTF-8"),"delimiter":esc(x.attrib.get("fieldsTerminatedBy",r"\t")),
           "quote":esc(x.attrib.get("fieldsEnclosedBy","")),"escape":esc(x.attrib.get("fieldsEscapedBy","")),
           "header":int(x.attrib.get("ignoreHeaderLines","0"))}
        assert len(s["delimiter"])==1 and len(s["quote"])<=1 and len(s["escape"])<=1 and s["header"]>=0
        rows.append(s)
    return rows

def records(z,s,key_kind):
    keys=[i for k,i in s["id_fields"] if k==key_kind]
    assert len(keys)==1,"missing or ambiguous core link"
    ki=keys[0];mx=max([ki]+list(s["fields"].values()))
    for path in s["paths"]:
        with z.open(path) as b,io.TextIOWrapper(b,encoding=s["encoding"],newline="") as f:
            args={"delimiter":s["delimiter"],"quoting":csv.QUOTE_MINIMAL if s["quote"] else csv.QUOTE_NONE}
            if s["quote"]:args["quotechar"]=s["quote"]
            if s["escape"]:args["escapechar"]=s["escape"]
            dr=csv.reader(f,**args)
            for _ in range(s["header"]):next(dr,None)
            for line in dr:
                if not line:continue
                assert len(line)>mx,"row shorter than declared schema"
                r=dict(s["defaults"])
                for k,i in s["fields"].items():
                    if present(line[i]) or k not in r:r[k]=line[i]
                yield line[ki],r

def audit(z,receipt,names):
    members=z.infolist()
    assert len(members)<=200 and sum(i.file_size for i in members)<=1024**3,"expanded archive cap"
    assert len({i.filename for i in members})==len(members),"duplicate archive member"
    assert z.testzip() is None,"ZIP CRC failure"
    metas=[i.filename for i in members if PurePosixPath(i.filename).name=="meta.xml"]
    assert len(metas)==1,"ambiguous meta.xml"
    ss=schema(z,metas[0])
    receipt["schema"]=ss
    core=[s for s in ss if s["kind"]=="core"]
    ex=[s for s in ss if s["kind"]=="extension" and s["rowType"].casefold()=="occurrence"]
    assert len(core)==1 and core[0]["rowType"].casefold()=="event" and ex,"required Event core and occurrence extension absent"
    event={};ec=C.Counter();duplicate=0;missing_id=0
    event_methods=C.Counter()
    for key,r in records(z,core[0],"id"):
        ec["rows"]+=1
        if not present(key):missing_id+=1;continue
        if key in event:duplicate+=1;continue
        d=day(r.get("eventDate"));c=cell_for(r.get("decimalLongitude"),r.get("decimalLatitude"))
        unc=number(r.get("coordinateUncertaintyInMeters"))
        effort=present(r.get("samplingEffort")) or ((number(r.get("sampleSizeValue")) or 0)>0 and present(r.get("sampleSizeUnit")))
        prot=present(r.get("samplingProtocol"));m=method(r.get("samplingProtocol"))
        timeok=d is not None and dt.date(2019,4,17)<=d<=dt.date(2023,3,16)
        precision=unc is not None and 0<unc<=1000
        for k,v in [("event_id",present(r.get("eventID"))),("parent_event",present(r.get("parentEventID"))),
                    ("location_id",present(r.get("locationID"))),("exact_day",d is not None),("gedi_period",timeok),("cell_in_gedi",c is not None),
                    ("uncertainty_present",unc is not None),("precision_le1000",precision),("protocol",prot),("effort",effort),
                    ("period_cell_precision",timeok and c is not None and precision),("period_cell_unknown_precision",timeok and c is not None and unc is None)]:
            ec[k]+=int(v)
        ok=timeok and c is not None and precision and prot and effort
        ec["eligible_event"]+=int(ok);event_methods[m]+=1
        event[key]={"d":d,"cell":c,"ok":ok,"method":m,"protocol":r.get("samplingProtocol",""),
                    "coordinates":(number(r.get("decimalLongitude")),number(r.get("decimalLatitude"))),"unc":unc}
    receipt["event_counts"]=dict(ec);receipt["event_methods"]=dict(event_methods);receipt["duplicate_event_core_ids"]=duplicate;receipt["missing_event_core_ids"]=missing_id
    assert not duplicate and not missing_id,"event ID integrity failure"
    oc=C.Counter();bats=C.Counter();labels=set();method_labels=set();matched_events=set();eligible_days=C.defaultdict(set);all_days=set()
    for k,e in event.items():
        if e["ok"]:
            all_days.add((e["d"],e["cell"]))
            if e["method"] in {"capture","acoustic"}:eligible_days[e["method"]].add((e["d"],e["cell"]))
    dangling=0
    for ext in ex:
        for key,r in records(z,ext,"coreid"):
            oc["rows"]+=1
            if key not in event:dangling+=1;continue
            e=event[key];s=normalized_taxon(r)
            order=str(r.get("order","")).strip().casefold()
            bat=order=="chiroptera" or (not present(order) and s in names)
            if not bat:
                oc["explicit_nonbat" if present(order) else "order_unresolved"]+=1
                continue
            oc["bat_or_exact_trait_rows"]+=1
            oc["explicit_bat_order"]+=int(order=="chiroptera")
            if s is None:oc["bat_unresolved_species"]+=1
            else:bats[s]+=1
            pos=positive(r);oc[pos]+=1
            if s not in names:continue
            oc["trait_exact_rows"]+=1
            # Record event/occurrence conflicts rather than silently choose competing coordinates/dates.
            conflict=False
            if present(r.get("eventDate")):
                dd=day(r["eventDate"])
                if dd is None or dd!=e["d"]:oc["event_date_conflict"]+=1;conflict=True
            if present(r.get("decimalLongitude")) or present(r.get("decimalLatitude")):
                xy=(number(r.get("decimalLongitude")),number(r.get("decimalLatitude")))
                if any(v is None for v in xy+e["coordinates"]) or not all(abs(a-b)<=1e-8 for a,b in zip(xy,e["coordinates"])):
                    oc["event_coordinate_conflict"]+=1;conflict=True
            if present(r.get("coordinateUncertaintyInMeters")):
                if number(r["coordinateUncertaintyInMeters"])!=e["unc"]:oc["event_uncertainty_conflict"]+=1;conflict=True
            em=e["method"];om=method(r.get("samplingProtocol",""),r.get("basisOfRecord",""))
            if om not in {"unknown",em} and em!="unknown":
                oc["event_method_conflict"]+=1;conflict=True
            if not e["ok"] or conflict or pos not in {"explicit_positive","count_positive"}:continue
            labels.add((s,e["d"],e["cell"]));matched_events.add(key)
            # Use documented event method; occurrence metadata alone cannot certify a method.
            method_labels.add((em,s,e["d"],e["cell"]))
    receipt["occurrence_counts"]=dict(oc);receipt["dangling_occurrence_rows"]=dangling
    receipt["exact_bat_names"]=len(bats);receipt["exact_trait_names_all_dates"]=sorted(names&set(bats))
    assert dangling==0,"occurrence to event join incomplete"
    receipt["eligible_event_days"]=len(all_days)
    receipt["eligible_event_cells"]=len({c for d,c in all_days})
    receipt["eligible_event_core_ids_with_trait_positive"]=len(matched_events)
    receipt["eligible_method_days"]={m:len(v) for m,v in eligible_days.items()}
    receipt["eligible_method_labels"]={m:sum(mm==m for mm,*_ in method_labels) for m in ("acoustic","capture","specimen","mixed","unknown")}
    return {"labels":labels,"methods":method_labels,"days":dict(eligible_days),"all_days":all_days}

def support(labels,days,excluded):
    def one(drop):
        l={(s,d,c) for s,d,c in labels if s not in drop}
        by=C.defaultdict(set)
        for s,d,c in l:by[s].add(c)
        ok={s for s,v in by.items() if len(v)>=5}
        ng=len({s.split("_")[0] for s in ok});cells=len({c for d,c in days})
        return {"event_cells":cells,"label_cells":len({c for s,d,c in l}),"species_cell_day_labels":len(l),
                "exact_trait_species":len(by),"species_ge5_cells":len(ok),"genera_ge5_cells":ng,
                "species_cell_counts":{s:len(v) for s,v in sorted(by.items())},
                "pass":cells>=30 and len(ok)>=10 and ng>=5}
    return {"full":one(set()),"excluded":one(excluded)}

def bridge(left,right,excluded):
    common=left["days"].get("capture",set()) & right["days"].get("acoustic",set())
    lc=C.defaultdict(set);rc=C.defaultdict(set)
    for m,s,d,c in left["methods"]:
        if m=="capture" and (d,c) in common:lc[s].add(c)
    for m,s,d,c in right["methods"]:
        if m=="acoustic" and (d,c) in common:rc[s].add(c)
    def one(drop):
        species=(set(lc)&set(rc))-drop
        both={s for s in species if min(len(lc[s]),len(rc[s]))>=5}
        n=len({c for d,c in common});ng=len({s.split("_")[0] for s in species})
        return {"paired_cell_days":len(common),"paired_cells":n,"common_trait_species":len(species),"common_genera":ng,
                "common_species_ge5_cells_both":len(both),"method_cell_counts":{s:[len(lc[s]),len(rc[s])] for s in sorted(species)},
                "pass":n>=20 and len(species)>=10 and ng>=5 and len(both)>=5}
    return {"full":one(set()),"excluded":one(excluded)}

def get_json(url):
    r=requests.get(url,timeout=(15,60));r.raise_for_status();return r.json()
def https(url):
    p=urlsplit(url);assert p.scheme in {"http","https"} and p.hostname and not p.username and not p.password
    return urlunsplit(("https",p.netloc,p.path,p.query,p.fragment))
def selftest():
    assert method("redes de niebla")=="capture" and method("Grabación acústica")=="acoustic"
    assert method("bat detector and mist net")=="mixed"
    assert day("2020-02-29") and day("2020-01-01/2020-02-02") is None
    assert normalized_taxon({"taxonRank":"species","genus":"A","specificEpithet":"x"})=="a_x"
    assert normalized_taxon({"taxonRank":"genus","scientificName":"A x"}) is None
    assert positive({"occurrenceStatus":"absent","individualCount":"1"})=="explicit_absence"
    assert cell_for("0","0") is None and cell_for("10","60") is None
    e={"labels":{("a_x",dt.date(2020,1,1),(1,2))},"methods":{("capture","a_x",dt.date(2020,1,1),(1,2))},"days":{"capture":{(dt.date(2020,1,1),(1,2))}}}
    f={"methods":{("acoustic","a_x",dt.date(2020,1,1),(1,2))},"days":{"acoustic":{(dt.date(2020,1,1),(1,2))}}}
    assert bridge(e,f,set())["full"]["common_trait_species"]==1
    print("V56_SELFTEST_PASS",flush=True)

def main():
    o={"status":"START","contract":CONTRACT,"scope":"survey-source support only; no ecology scores","sources":{}}
    save(o)
    try:
        selftest();names,excluded=roster()
        prior=pinned_json(15438236935,"c2127b9bf62f03a631e7892811ac8defaefbe28a3ddcfe9d0ff42f5eeb70f318","macro_fd_v53a_result.json","c1906065220dcbce751146a7483fd5e7d9388ce39477361abc73a091d90ed3c8")
        assert prior["status"]=="DISCOVERY_PARTIAL"
        sources={r["key"]:r for r in prior["event_sources"]}
        admitted={};used=0
        for key,family in SOURCES.items():
            o["current_source"]=key;o["status"]="SOURCE_ARCHIVE";save(o)
            p=sources[key];rec={"programme":family,"v53a_recent_rows":p["count_by_window"]["2019,2025"],"status":"START"}
            o["sources"][key]=rec
            try:
                assert rec["v53a_recent_rows"]>=500 and len(p["endpoints"])==1
                expected=p["endpoints"][0]["url"]
                meta=get_json("https://api.gbif.org/v1/dataset/"+key)
                assert meta["key"]==key and meta["type"]=="SAMPLING_EVENT"
                eps=[e["url"] for e in meta.get("endpoints",[]) if e.get("type")=="DWC_ARCHIVE"]
                assert len(eps)==1 and https(eps[0])==https(expected),"registered endpoint changed"
                assert meta.get("license")==p.get("license"),"registry license changed"
                rec["registry"]={k:meta.get(k) for k in ("key","title","type","doi","license","version","modified")}
                rec["archive_url"]=https(expected)
                with tempfile.TemporaryDirectory() as tmp:
                    path=Path(tmp)/"archive.zip";h=hashlib.sha256();n=0
                    with requests.get(rec["archive_url"],stream=True,timeout=(20,90)) as r:
                        rec["http"]=r.status_code;r.raise_for_status()
                        assert urlsplit(r.url).scheme=="https"
                        size=int(r.headers.get("Content-Length") or 0)
                        cap=min(150*1024**2,MAX_TOTAL-used)
                        assert size<=cap and cap>0,"compressed source cap"
                        with path.open("wb") as f:
                            for b in r.iter_content(1024**2):
                                n+=len(b);used+=len(b)
                                assert n<=cap and used<=MAX_TOTAL,"download cap"
                                h.update(b);f.write(b)
                    rec["archive_bytes"]=n;rec["archive_sha256"]=h.hexdigest()
                    with zipfile.ZipFile(path) as z:info=audit(z,rec,names)
                rec["support"]=support(info["labels"],info["all_days"],excluded)
                rec["status"]="SOURCE_CENSUS_COMPLETE";admitted[key]=info
            except Exception as e:
                rec["status"]="SOURCE_OR_SCHEMA_STOP";rec["error_type"]=type(e).__name__
                if isinstance(e,(AssertionError,ValueError,KeyError,zipfile.BadZipFile,ET.ParseError)):rec["validation"]=str(e)[:200]
                # No raw input, occurrence IDs, or coordinates in errors.
            save(o)
        o.pop("current_source",None)
        o["programmes"]={}
        for family in sorted(set(SOURCES.values())):
            ks=[k for k,f in SOURCES.items() if f==family and k in admitted]
            labels=set().union(*(admitted[k]["labels"] for k in ks))
            days=set().union(*(admitted[k]["all_days"] for k in ks))
            r=support(labels,days,excluded)
            o["programmes"][family]={"admitted_archives":len(ks),"expected_archives":sum(f==family for f in SOURCES.values()),"support":r}
        o["programmes_passing_both"]=sum(v["support"]["full"]["pass"] and v["support"]["excluded"]["pass"] for v in o["programmes"].values())
        if all(k in admitted for k in COLOMBIA):
            o["magdalena_bridge"]=bridge(admitted[COLOMBIA[0]],admitted[COLOMBIA[1]],excluded)
        else:o["magdalena_bridge"]={"status":"SOURCE_NOT_ADMITTED"}
        o["status"]="SOURCE_CENSUS_COMPLETE" if len(admitted)==len(SOURCES) else "SOURCE_CENSUS_PARTIAL"
        o["admitted_archives"]=len(admitted)
        o["programme_support_pass"]=o["programmes_passing_both"]>=2
        save(o)
    except Exception as e:
        o["status"]="GLOBAL_SOURCE_STOP";o["error_type"]=type(e).__name__
        if isinstance(e,(AssertionError,ValueError)):o["validation"]=str(e)[:200]
        save(o);raise

if __name__=="__main__":main()

"""Public NPS network source and effort-key audit. No raw location or occurrence export."""
import collections,csv,hashlib,html,io,json,os,re,subprocess,zipfile
from pathlib import Path
from urllib.parse import urljoin,urlparse
import requests
OUT=Path("monitoring_network_intake");OUT.mkdir(exist_ok=True)
TMP=Path("intake_private");TMP.mkdir(exist_ok=True)
R={"status":"START","design":"ddd757862ad4cc1647991604fe4097cf3c8a9fa2","sources":{},"limits":["Public catalog scope is not independent sample support.","Deployment dates do not establish functioning detector nights.","No occurrence zero inferred.","No raw coordinates, records, observer names or source paths exported."]}
CAP=150*1024**2;TOTAL=350*1024**2;used=0
S=requests.Session();S.headers.update({"User-Agent":"batter-public-research/1.0","Accept-Encoding":"identity"})
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n");print("INTAKE",R["status"],flush=True)
def need(ok,msg):
    if not ok:raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def get(url,path,entry,cap=CAP):
    global used
    need(urlparse(url).scheme=="https" and urlparse(url).hostname in ["irma.nps.gov","iris.fws.gov"],"unapproved original host")
    cap=min(cap,TOTAL-used);need(cap>0,"total byte cap")
    with S.get(url,stream=True,timeout=(15,45)) as q:
        entry.update(http=q.status_code,redirect_host=urlparse(q.url).hostname,content_type=q.headers.get("Content-Type"),declared_bytes=q.headers.get("Content-Length"))
        save();q.raise_for_status()
        if q.headers.get("Content-Length"):need(int(q.headers["Content-Length"])<=cap,"declared byte budget")
        n=0;h=hashlib.sha256()
        with path.open("wb") as f:
            for b in q.iter_content(1024*1024):
                n+=len(b);used+=len(b);need(n<=cap and used<=TOTAL,"byte budget");h.update(b);f.write(b)
        entry.update(bytes=n,sha256=h.hexdigest())
    return path
def command(args,timeout=30):
    return subprocess.check_output(args,stderr=subprocess.PIPE,timeout=timeout).decode("utf-8",errors="replace")
def header_fields(fields):
    return [str(x)[:120] for x in fields]
KEY=re.compile(r"(?i)(?:^id$|(?:event|survey|deploy|location|site|detector|visit|sample|record|night|project|taxon|species)[ _-]?(?:id|key|code|uuid|guid)$)")
DATE=re.compile(r"(?i)(?:date|night|year|start|end|duration|effort|hour|minute|uptime|valid|operat|status|review|manual|classif)")
def aggregate_rows(it,fields,count_limit=1000000):
    keys=[k for k in fields if KEY.search(k)]
    date=[k for k in fields if DATE.search(k) and re.search(r"date|night|year|start|end",k,re.I)]
    unique={k:set() for k in keys};nonempty=collections.Counter();years={k:collections.Counter() for k in date}
    n=0;bad=0
    for row in it:
        n+=1
        if n>count_limit:raise ValueError("row cap")
        if None in row:bad+=1
        for k in keys:
            x=str(row.get(k) or "").strip()
            if x:nonempty[k]+=1;unique[k].add(sha(x.encode()))
        for k in date:
            x=str(row.get(k) or "").strip()
            m=re.search(r"(?:^|[/-])((?:19|20)\d{2})(?:$|[-/ T])",x)
            if m:years[k][m.group(1)]+=1
    return {"rows_scanned":n,"malformed_rows":bad,"key_counts":{k:{"nonempty":nonempty[k],"unique":len(unique[k])} for k in keys},"year_candidates":{k:dict(v) for k,v in years.items() if v}},unique
def csv_profile(path):
    with path.open("rb") as f:b=f.read(4096)
    enc="utf-8-sig"
    try:s=b.decode(enc)
    except UnicodeDecodeError:enc="cp1252";s=b.decode(enc)
    try:dia=csv.Sniffer().sniff(s,delimiters=",;\t|")
    except csv.Error:dia=csv.excel
    with path.open("r",encoding=enc,errors="strict",newline="") as f:
        it=csv.DictReader(f,dialect=dia);fields=it.fieldnames or []
        need(bool(fields) and len(fields)==len(set(fields)),"CSV header")
        r,keys=aggregate_rows(it,fields);r.update(type="csv",columns=header_fields(fields))
    return r,keys
def mdb_profile(path):
    tabs=[t.strip() for t in command(["mdb-tables","-1",str(path)]).splitlines() if t.strip()]
    need(0<len(tabs)<=300,"Access table inventory")
    out=[];keysets={}
    for t in tabs:
        try:
            # Access tables can contain large linked external tables. Count local tables only.
            p=subprocess.run(["mdb-count",str(path),t],stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=12)
            n=int(p.stdout.decode().strip()) if p.returncode==0 and p.stdout.decode().strip().isdigit() else None
            e={"table":t,"rows":n}
            p=subprocess.Popen(["mdb-export",str(path),t],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True,encoding="utf-8",errors="replace")
            try:
                h=p.stdout.readline();fields=next(csv.reader([h]),[]) if h else []
            finally:
                p.terminate()
                try:p.wait(timeout=2)
                except subprocess.TimeoutExpired:p.kill();p.wait()
            e["columns"]=header_fields(fields)
            # Only bounded candidate relational tables; no acoustic/audio row content is retained.
            if n is not None and 0<n<=1000000 and fields and any(KEY.search(k) or DATE.search(k) for k in fields):
                p=subprocess.Popen(["mdb-export",str(path),t],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True,encoding="utf-8",errors="replace")
                try:
                    it=csv.DictReader(p.stdout);r,k=aggregate_rows(it,it.fieldnames or []);code=p.wait(timeout=15)
                    if code==0 and r["rows_scanned"]==n:
                        e["aggregate"]=r;keysets[t]=k
                    else:e["aggregate_status"]="count_or_export_mismatch"
                finally:
                    if p.poll() is None:p.kill();p.wait()
            out.append(e)
        except Exception as x:out.append({"table":t,"error_type":type(x).__name__})
    joins=[]
    for t,k in keysets.items():
        for u,l in keysets.items():
            if t>=u:continue
            for a,x in k.items():
                for b,y in l.items():
                    if a.casefold()!=b.casefold() or not x or not y:continue
                    common=len(x&y)
                    if common:joins.append({"table1":t,"table2":u,"column1":a,"column2":b,"unique1":len(x),"unique2":len(y),"intersection":common})
    return {"type":"access","tables":out,"exact_column_name_key_overlap":joins[:300],"key_overlap_count":len(joins)}
def inspect(path):
    with path.open("rb") as f:magic=f.read(64)
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            info=[x for x in z.infolist() if not x.is_dir()]
            need(len(info)<=2000 and sum(x.file_size for x in info)<=400*1024**2,"ZIP expansion budget")
            need(z.testzip() is None,"ZIP CRC")
            a=[]
            for i,x in enumerate(info):
                # No embedded sample paths, source filenames with personal names or coordinates exported.
                suff=Path(x.filename).suffix.lower()
                e={"member_index":i,"extension":suff,"bytes":x.file_size}
                if suff in [".accdb",".mdb",".csv",".tsv"] and x.file_size<=80*1024**2:
                    p=TMP/f"member_{path.stem}_{i}{suff}";p.write_bytes(z.read(x))
                    try:
                        if suff in [".accdb",".mdb"]:e["profile"]=mdb_profile(p)
                        else:e["profile"]=csv_profile(p)[0]
                    except Exception as ex:e["error_type"]=type(ex).__name__
                    finally:p.unlink(missing_ok=True)
                a.append(e)
            return {"type":"zip","members":a,"total_uncompressed_bytes":sum(x.file_size for x in info)}
    if b"Standard ACE DB" in magic or b"Standard Jet DB" in magic:
        return mdb_profile(path)
    if path.suffix.lower()==".csv":return csv_profile(path)[0]
    if path.suffix.lower()==".xml":
        import xml.etree.ElementTree as ET
        root=ET.parse(path).getroot();return {"type":"xml","root_tag":root.tag,"element_counts":dict(collections.Counter(x.tag.split("}")[-1] for x in root.iter()))}
    if magic.lstrip().lower().startswith((b"<html",b"<!doctype",b"<?xml")):return {"type":"html_or_xml_not_expected_data"}
    return {"type":"unrecognized"}
def intake(name,url,suffix):
    e=R["sources"].setdefault(name,{"url":url,"status":"START"});R["status"]="SOURCE_"+name;save()
    p=TMP/(name+suffix)
    try:
        get(url,p,e);e["profile"]=inspect(p);e["status"]="PROFILED" if e["profile"]["type"] not in ["unrecognized","html_or_xml_not_expected_data"] else "SIGNATURE_STOP"
    except Exception as ex:e.update(status="SOURCE_STOP",error_type=type(ex).__name__)
    finally:p.unlink(missing_ok=True);save()
def discover_glkn():
    url="https://irma.nps.gov/DataStore/Reference/Profile/2289915";e=R["sources"]["glkn_catalog"]={"url":url,"status":"START"};R["status"]="GLKN_CATALOG";save()
    p=TMP/"glkn_catalog.html"
    try:
        get(url,p,e,2*1024**2)
        s=html.unescape(p.read_text(encoding="utf-8",errors="replace"))
        links=sorted(set(urljoin(url,x) for x in re.findall(r'''(?:href|data-url)\s*=\s*["']([^"']+)["']''',s,re.I) if re.search(r"/DataStore/(?:DownloadFile|FileSource/Get)/\d+",x,re.I) and ("2289915" in x or "DownloadFile" in x)))
        links=[u for u in links if urlparse(u).hostname=="irma.nps.gov" and urlparse(u).scheme=="https"]
        e.update(status="PUBLISHED_LINKS_FOUND" if links else "NO_PUBLISHED_FILE_LINKS",links=links[:12]);save()
        for i,u in enumerate(links[:4]):
            intake("glkn_file_"+str(i+1),u,".bin")
    except Exception as ex:e.update(status="SOURCE_STOP",error_type=type(ex).__name__)
    finally:p.unlink(missing_ok=True);save()
def main():
    R["runtime"]={"mdbtools_available":bool(command(["mdb-ver","--version"],5))} if False else {"mdbtools_available":True}
    intake("midn_virginia_2019","https://irma.nps.gov/DataStore/DownloadFile/636745?Reference=2271992",".accdb")
    intake("glen_canyon_2019","https://irma.nps.gov/DataStore/DownloadFile/629924?Reference=2266883",".accdb")
    discover_glkn()
    intake("new_river_metadata_2022","https://irma.nps.gov/DataStore/DownloadFile/706035?Reference=2301670",".xml")
    intake("new_river_archive_2022","https://irma.nps.gov/DataStore/DownloadFile/695551?Reference=2301670",".zip")
    # Historical source only. No data extraction or contemporary join.
    u="https://iris.fws.gov/APPS/ServCat/DownloadFile/165800?Reference=112151";e=R["sources"]["fws_historical"]={"url":u,"status":"HISTORICAL_NOT_ADMITTED"}
    try:
        with S.head(u,allow_redirects=True,timeout=(12,25)) as q:e.update(http=q.status_code,redirect_host=urlparse(q.url).hostname,declared_bytes=q.headers.get("Content-Length"),content_type=q.headers.get("Content-Type"))
    except Exception as x:e["error_type"]=type(x).__name__
    R["total_downloaded_bytes"]=used;R["status"]="INTAKE_COMPLETE_SCHEMA_ONLY";save()
if __name__=="__main__":
    save()
    try:main()
    except Exception as ex:R.update(status="STOP",error_type=type(ex).__name__);save();raise

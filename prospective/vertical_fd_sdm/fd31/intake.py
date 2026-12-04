"""FD31 source intake; no automatic ecological scoring."""
import hashlib, io, json, pathlib, re, zipfile, urllib.parse
import requests
from openpyxl import load_workbook
from docx import Document
from bs4 import BeautifulSoup
OUT=pathlib.Path("fd31_out");OUT.mkdir(exist_ok=True)
raw=OUT/"public_sources";raw.mkdir(exist_ok=True)
receipt={"status":"SOURCE_INTAKE_ONLY","requests":[],"files":[],"schemas":[]}
S=requests.Session()
S.headers.update({"User-Agent":"FD31 research reproducibility intake (public research data; requests)"})
def safe(name):return re.sub(r"[^A-Za-z0-9._-]+","_",name)[:180]
def save():
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,ensure_ascii=False,default=str)+"\n")
def get(url,label,cap=8_000_000):
    entry={"label":label,"url":url}
    try:
        with S.get(url,timeout=(12,25),stream=True) as r:
            entry.update(http=r.status_code,final_url=r.url,content_type=r.headers.get("Content-Type"))
            if not r.ok:return None
            chunks=[];n=0
            for c in r.iter_content(65536):
                n+=len(c)
                if n>cap:entry["stop"]="size cap";return None
                chunks.append(c)
            b=b"".join(chunks)
            entry.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
            return b
    except (requests.RequestException,ValueError) as e:
        entry["error"]=str(e)[:250];return None
    finally:
        receipt["requests"].append(entry);save()
def add(name,b,origin,expected=None):
    name=safe(name)
    item={"name":name,"origin":origin,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest()}
    if expected:
        alg,val=expected
        try:item["published_checksum_matches"]=hashlib.new(alg,b).hexdigest().lower()==val.lower()
        except ValueError:item["published_checksum_matches"]=None
        if item["published_checksum_matches"] is False:
            receipt["files"].append(item);save();return
    if name.endswith((".xlsx",".docx",".zip")):
        try:
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                if z.testzip() is not None:raise ValueError("CRC")
        except (zipfile.BadZipFile,ValueError):
            item["stop"]="invalid ZIP container";receipt["files"].append(item);save();return
    if name.endswith((".csv",".txt",".md",".R",".r")) and b.lstrip().startswith(b"<"):
        item["stop"]="unexpected HTML/XML";receipt["files"].append(item);save();return
    (raw/name).write_bytes(b);receipt["files"].append(item);save()
    if name.endswith(".xlsx"):
        w=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        for sh in w:
            rows=[]
            for i,row in enumerate(sh.iter_rows(values_only=True),1):
                if i>10:break
                rows.append([str(v)[:100] if v is not None else None for v in row[:32]])
            receipt["schemas"].append({"file":name,"sheet":sh.title,"dimensions":[sh.max_row,sh.max_column],"first_rows":rows})
    elif name.endswith(".docx"):
        d=Document(io.BytesIO(b))
        for i,t in enumerate(d.tables):
            rows=[[c.text.strip()[:180] for c in r.cells] for r in t.rows]
            flat=" ".join(" ".join(r) for r in rows).lower()
            if re.search(r"bat|pipistrell|myotis|rhinoloph|vespertil|nyctalus|murina|eptesicus",flat):
                receipt["schemas"].append({"file":name,"table":i,"rows":len(rows),"columns":len(rows[0]) if rows else 0,"table_rows":rows[:45]})
        for i,p in enumerate(d.paragraphs):
            txt=p.text.strip()
            if re.search(r"table s3\.[45]|bat species|bat passes|bat activity|bat survey",txt,re.I):
                receipt["schemas"].append({"file":name,"paragraph":i,"text":txt[:400]})
    elif name.endswith((".csv",".txt",".md",".R",".r")):
        txt=b.decode("utf-8-sig",errors="replace")
        if name.endswith(".csv"):rec=txt.splitlines()[:8]
        else:rec=[s[:300] for s in txt.splitlines() if re.search(r"bat|predator|strat|canopy|understor",s,re.I)][:30]
        receipt["schemas"].append({"file":name,"first_or_matching_lines":rec})
    save()
def api_json(url,label):
    b=get(url,label)
    if not b:return None
    try:return json.loads(b)
    except (json.JSONDecodeError,UnicodeError):
        receipt.setdefault("warnings",[]).append(label+" returned non-JSON");return None
def linked(obj,key):
    x=obj.get("_links",{}).get(key,{})
    if isinstance(x,dict):return x.get("href")
    return x if isinstance(x,str) else None
def official(link):
    url=urllib.parse.urljoin("https://datadryad.org",link)
    if urllib.parse.urlparse(url).hostname not in {"datadryad.org","www.datadryad.org"}:raise ValueError("unexpected link")
    return url
doi="10.5061/dryad.xpnvx0kq2"
meta=api_json("https://datadryad.org/api/v2/datasets/"+urllib.parse.quote("doi:"+doi,safe=""),"dryad_dataset")
if meta:
    receipt["dryad"]={"identifier":meta.get("identifier"),"title":meta.get("title"),"versionNumber":meta.get("versionNumber")}
    vl=linked(meta,"stash:version")
    if not vl:
        vs=linked(meta,"stash:versions")
        if vs:
            vobj=api_json(official(vs),"dryad_versions")
            entries=(vobj or {}).get("_embedded",{}).get("stash:versions",[])
            if entries:vl=linked(entries[0],"self")
    if vl:
        ver=api_json(official(vl),"dryad_version")
        if ver:
            receipt["dryad"]["version"]=ver.get("versionNumber")
            fl=linked(ver,"stash:files")
            if fl:
                files=api_json(official(fl),"dryad_files")
                allfiles=(files or {}).get("_embedded",{}).get("stash:files",[])
                receipt["dryad"]["listed_files"]=[{"path":x.get("path"),"size":x.get("size"),"digest":x.get("digest"),"digestType":x.get("digestType")} for x in allfiles]
                for x in allfiles:
                    n=str(x.get("path","")).rsplit("/",1)[-1];size=x.get("size",0) or 0
                    if not n or size>8_000_000 or not n.lower().endswith((".xlsx",".csv",".txt",".md",".r",".docx")):continue
                    dl=linked(x,"stash:download")
                    if not dl:continue
                    b=get(official(dl),"dryad_file_"+n)
                    if b:
                        alg=str(x.get("digestType","")).lower().replace("-","")
                        val=x.get("digest")
                        add(n,b,"Dryad "+doi,(alg,str(val)) if alg and val else None)
# Official publisher supplement: public paper lists exact filename.
b=get("https://besjournals.onlinelibrary.wiley.com/doi/suppl/10.1111/1365-2656.14146/supinfo/jane14146-sup-0001-Supinfo.docx","Wiley_supporting_information")
if b:add("jane14146-sup-0001-Supinfo.docx",b,"Wiley DOI 10.1111/1365-2656.14146")
# Existing open article candidate, only direct links actually exposed by the publisher page.
url="https://www.sciencedirect.com/science/article/pii/S0378112726008807"
b=get(url,"Cistrone_publisher_page")
if b:
    soup=BeautifulSoup(b,"html.parser")
    links=[]
    for a in soup.find_all("a",href=True):
        h=a["href"];label=a.get_text(" ",strip=True)
        if re.search(r"supplement|mmc\d",h+" "+label,re.I):
            links.append({"label":label[:100],"url":urllib.parse.urljoin(url,h)})
    receipt["Cistrone_public_links"]=links[:30]
receipt["status"]="SOURCE_INTAKE_COMPLETE_NO_SCORING"
save()
# Log compact metadata; artifacts contain exact retrieved sources and fuller schemas.
print("FD31_RESULT "+json.dumps(receipt,ensure_ascii=False,default=str),flush=True)

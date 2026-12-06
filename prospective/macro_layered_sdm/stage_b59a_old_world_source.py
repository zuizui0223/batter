"""B59A publisher-linked original supplement acquisition and schema audit, no ecological scoring."""
import hashlib, io, json, re, sys, zipfile
from pathlib import Path
from urllib.parse import urljoin, urlparse, unquote
import requests
from bs4 import BeautifulSoup
from openpyxl import load_workbook

OUT=Path(sys.argv[1]); OUT.mkdir(parents=True,exist_ok=True)
DOI="10.3389/fevo.2021.641411"
PAGE="https://www.frontiersin.org/journals/ecology-and-evolution/articles/"+DOI+"/full"
s=requests.Session(); s.headers.update({"User-Agent":"Mozilla/5.0 (compatible; research-source-audit/1.0)"})
events=[]; candidates={}; files=[]
def get(url, **kw):
    try:
        r=s.get(url,timeout=35,**kw)
        events.append({"url":url,"final_url":r.url,"http":r.status_code,"bytes":len(r.content),"content_type":r.headers.get("Content-Type","")})
        return r if r.ok else None
    except requests.RequestException as e:
        events.append({"url":url,"error":str(e)}); return None
def add(url, label, provenance, priority):
    u=urljoin(PAGE,url.replace("&amp;","&").replace(r"\u0026","&"))
    if urlparse(u).scheme!="https":return
    if u not in candidates or candidates[u]["priority"]<priority:
        candidates[u]={"label":label[:500],"provenance":provenance,"priority":priority}
def norm(s):return re.sub(r"[^a-z0-9]+"," ",str(s).lower()).strip()
def related(text):return DOI in str(text).lower() or "critical importance of old world fruit bats" in str(text).lower()
for u in [PAGE,"https://www.frontiersin.org/articles/"+DOI+"/full"]:
    r=get(u)
    if r is None:continue
    page=r.text; soup=BeautifulSoup(page,"html.parser")
    if not related(page):continue
    (OUT/("publisher_"+str(len(events))+".html")).write_text(page)
    for a in soup.find_all("a",href=True):
        href=a["href"]; label=a.get_text(" ",strip=True); h=norm(unquote(href)); l=norm(label)
        exact=bool(re.search(r"(?:data sheet|supplementary information|supplementary material|table) 2(?: |$)",l) or "pteropodid plant interactions database" in l)
        filename=bool(re.search(r"(?:data sheet|datasheets|supplementary material|supplementary information) 2(?: |$)",h))
        binary=bool(re.search(r"\.(xlsx?|csv|zip)(?:[/?#]|$)",href,re.I) or "/file/" in href)
        if binary and (exact or filename):add(href,label,"publisher anchor",3 if exact else 2)
    # Some Frontiers versions expose links only in serialized page metadata.
    for match in re.finditer(r'https?[^"\'<>\s\\]{8,600}',page):
        u2=unquote(match.group(0))
        if re.search(r"(?:data[_ -]?sheet[_ -]?2(?:[^0-9]|$)|datasheets[_ -]2(?:[^0-9]|$))",u2,re.I) and re.search(r"\.(xlsx?|csv|zip)(?:[/?#]|$)",u2,re.I):
            add(match.group(0),"Data Sheet 2","publisher serialized URL",2)
    if candidates:break
# Figshare public metadata; only accept explicitly related records and the labeled supplement.
if not candidates:
    try:
        r=s.post("https://api.figshare.com/v2/articles/search",json={"search_for":DOI,"limit":100},timeout=35)
        events.append({"url":r.url,"http":r.status_code,"bytes":len(r.content),"query":DOI})
        if r.ok:
            (OUT/"figshare_search.json").write_bytes(r.content)
            for a in r.json():
                if not related(a):continue
                detail=get("https://api.figshare.com/v2/articles/"+str(a["id"]))
                if detail is None:continue
                d=detail.json()
                if not related(d):continue
                title=norm(d.get("title",""))
                for f in d.get("files",[]):
                    name=norm(f.get("name",""))
                    if ("data sheet 2" in title or "supplementary information 2" in title or "data sheet 2" in name or "pteropodid plant interactions database" in title) and f.get("downloadUrl"):
                        add(f["downloadUrl"],f.get("name",""),"figshare article "+str(a["id"]),3)
    except (requests.RequestException,ValueError,KeyError,TypeError) as e:events.append({"figshare_error":str(e)})
# Explicit filename candidates are retrieval probes, not authenticated source links.
# Save bytes if workbook, but never mark a probe as verified solely because it parses.
if not candidates:
    for ext in ["xlsx","XLSX","xls","XLS"]:
        filename="Data_Sheet_2."+ext
        u="https://www.frontiersin.org/api/v4/articles/641411/file/"+filename+"/641411_supplementary-materials_datasheets_2_"+ext.lower()+"/1"
        add(u,filename,"unverified publisher endpoint probe",0)
def audit_xlsx(raw, fn):
    wb=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    sheets=[]
    for w in wb:
        preview=[]
        for row in w.iter_rows(min_row=1,max_row=12,max_col=min(w.max_column or 40,60),values_only=True):
            preview.append([str(v)[:300] if v is not None else None for v in row])
        sheets.append({"sheet":w.title,"max_row":w.max_row,"max_col":w.max_column,"preview":preview})
    wb.close()
    return sheets
for url,meta in sorted(candidates.items(),key=lambda kv:-kv[1]["priority"])[:16]:
    r=get(url)
    if r is None:continue
    b=r.content; h=hashlib.sha256(b).hexdigest()
    if any(f["sha256"]==h for f in files):continue
    try:
        z=zipfile.ZipFile(io.BytesIO(b))
        if z.testzip() is not None:continue
        if "xl/workbook.xml" not in z.namelist():continue
        sheets=audit_xlsx(b,"")
    except Exception as e:
        events.append({"url":url,"workbook_audit_error":str(e)});continue
    fn="supplement_"+h[:12]+".xlsx";(OUT/fn).write_bytes(b)
    files.append({"filename":fn,"url":url,"final_url":r.url,"sha256":h,"bytes":len(b),**meta,"sheets":sheets})
verified=[f for f in files if f["priority"]>=2]
status="PUBLISHER_LINKED_WORKBOOK_REVIEW_REQUIRED" if len(verified)==1 else ("MULTIPLE_WORKBOOKS_REVIEW_REQUIRED" if len(verified)>1 else "SOURCE_STOP")
result={"stage":"B59A","doi":DOI,"status":status,"effect_scoring":False,"files":files,"candidates":candidates,"requests":events,
        "note":"No ecological effects. Original source identity, sheet semantics and reference/location schema must be reviewed before name matching; probes not admitted."}
(OUT/"result.json").write_text(json.dumps(result,indent=2,ensure_ascii=False))
print("B59A",json.dumps(result,ensure_ascii=False),flush=True)

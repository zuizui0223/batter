"""B59A diagnostic: inspect exact Figshare record and publisher supplement metadata; no effect scoring."""
import hashlib,io,json,re,sys,zipfile
from pathlib import Path
from urllib.parse import urljoin
import requests
from bs4 import BeautifulSoup
from openpyxl import load_workbook
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
DOI="10.3389/fevo.2021.641411"; ID=14375159
s=requests.Session();s.headers.update({"User-Agent":"Mozilla/5.0 (compatible; research-source-audit/1.0)"})
report={"stage":"B59A_METADATA_DIAGNOSTIC","effect_scoring":False,"files":[],"events":[]}
def get(url,limit=100_000_000):
    try:
        with s.get(url,timeout=45,stream=True) as r:
            e={"url":url,"final_url":r.url,"http":r.status_code,"type":r.headers.get("Content-Type")};report["events"].append(e)
            if not r.ok:return None
            b=bytearray()
            for part in r.iter_content(1024*128):
                b.extend(part)
                if len(b)>limit:e["stop"]="size limit";return None
            e["bytes"]=len(b);return bytes(b)
    except requests.RequestException as e:report["events"].append({"url":url,"error":str(e)});return None
def preview(raw,name,source):
    sha=hashlib.sha256(raw).hexdigest()
    f={"source":source,"name":name,"bytes":len(raw),"sha256":sha}
    try:
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            f["zip_members"]=z.namelist()[:100]
            if z.testzip() is not None:raise ValueError("zip CRC failure")
            if "xl/workbook.xml" in z.namelist():
                wb=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
                f["sheets"]=[{"name":w.title,"rows":w.max_row,"cols":w.max_column,
                  "preview":[[str(x)[:180] if x is not None else None for x in row] for row in w.iter_rows(min_row=1,max_row=8,max_col=min(w.max_column or 30,35),values_only=True)]} for w in wb]
                wb.close()
                (OUT/("workbook_"+sha[:12]+".xlsx")).write_bytes(raw)
            else:
                for m in z.infolist():
                    if m.filename.lower().endswith((".xlsx",".xlsm")) and m.file_size<50_000_000:
                        preview(z.read(m),m.filename,source+" member "+m.filename)
    except zipfile.BadZipFile:
        f["magic_hex"]=raw[:16].hex()
        if name.lower().endswith(".csv"):
            f["csv_preview"]=raw[:2000].decode("utf-8","replace")
            (OUT/("table_"+sha[:12]+".csv")).write_bytes(raw)
        elif name.lower().endswith((".xls",".pdf",".doc",".docx")):
            (OUT/("original_"+sha[:12]+Path(name).suffix.lower())).write_bytes(raw)
    except Exception as e:f["error"]=str(e)
    report["files"].append(f)
raw=get("https://api.figshare.com/v2/articles/"+str(ID))
if raw:
    (OUT/"figshare_14375159.json").write_bytes(raw)
    d=json.loads(raw)
    report["figshare_metadata"]={k:d.get(k) for k in ["id","title","doi","url_public_html","resource_doi","references","files"]}
    related=DOI in json.dumps(d).lower() or "critical importance of old world fruit bats" in str(d.get("title","")).lower()
    if related:
        for f in d.get("files",[]):
            name=f.get("name","");u=f.get("downloadUrl") or f.get("download_url")
            if not u:continue
            if f.get("size",0)>100_000_000:continue
            b=get(u)
            if b:
                if f.get("computed_md5") and hashlib.md5(b).hexdigest()!=f["computed_md5"]:
                    report["events"].append({"file":name,"stop":"metadata md5 mismatch"});continue
                preview(b,name,"figshare record "+str(ID))
    else:report["figshare_stop"]="unrelated record"
page=get("https://www.frontiersin.org/journals/ecology-and-evolution/articles/"+DOI+"/full",15_000_000)
if page:
    (OUT/"publisher.html").write_bytes(page)
    t=page.decode("utf-8","replace");soup=BeautifulSoup(t,"html.parser")
    links=[]
    for a in soup.find_all("a",href=True):
        h=a["href"];l=a.get_text(" ",strip=True)
        if re.search(r"supplement|data.sheet|\.xlsx|\.xls|\.csv|\.zip|figshare",h+" "+l,re.I):
            links.append({"href":h,"label":l[:200]})
    report["publisher_supplement_anchors"]=links[:200]
    needles=[]
    for match in re.finditer(r"(?i)(?:supplementary-materials|data_sheet_2|datasheets_2|\.xlsx|figshare\.com)",t):
        needles.append(t[max(0,match.start()-130):min(len(t),match.end()+130)])
        if len(needles)>=80:break
    report["publisher_metadata_fragments"]=needles
    (OUT/"publisher_supplement_links.json").write_text(json.dumps({"links":links,"fragments":needles},ensure_ascii=False,indent=2))
(OUT/"result.json").write_text(json.dumps(report,ensure_ascii=False,indent=2))
print("B59A_DIAG",json.dumps({k:v for k,v in report.items() if k!="publisher_metadata_fragments"},ensure_ascii=False),flush=True)
print("B59A_FRAGMENTS",json.dumps(report.get("publisher_metadata_fragments",[])[:35],ensure_ascii=False),flush=True)

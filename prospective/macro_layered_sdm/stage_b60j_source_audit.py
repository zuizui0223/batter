"""B60J public original supporting tables + coordinate census, no ecological scoring."""
import io,json,re,hashlib,sys,zipfile
from pathlib import Path
from urllib.parse import urljoin,urlparse
import requests
import pandas as pd
from bs4 import BeautifulSoup
from openpyxl import load_workbook
from docx import Document
import fitz
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def req(ok,m):
    if not bool(ok):raise ValueError(m)
R={"stage":"B60J","effect_scoring":False,"requests":[],"documents":[],"coordinate_audit":[]}
s=requests.Session();s.headers["User-Agent"]="EcologicalSourceAudit/1.0"
def get(u,cap=25_000_000):
    try:
        with s.get(u,timeout=(12,20),stream=True) as r:
            e={"url":u.split("?")[0],"http":r.status_code,"type":r.headers.get("Content-Type")};R["requests"].append(e)
            if not r.ok:return None
            b=bytearray()
            for q in r.iter_content(131072):
                b.extend(q)
                if len(b)>cap:e["stop"]="size bound";return None
            e["bytes"]=len(b);return bytes(b)
    except requests.RequestException as e:R["requests"].append({"url":u.split("?")[0],"error":type(e).__name__});return None
def save(b,n):
    p=OUT/(sha(b)[:12]+"_"+re.sub(r"[^a-zA-Z0-9._-]+","_",n));p.write_bytes(b);return p
def inspect(b,u,role):
    # Only real DOCX or PDF. Never treat HTML as data.
    h=sha(b)
    if any(x["sha256"]==h for x in R["documents"]):return
    if b.startswith(b"PK"):
        try:
            z=zipfile.ZipFile(io.BytesIO(b));req(z.testzip() is None,"CRC")
            req("word/document.xml" in z.namelist(),"Word signature")
            d=Document(io.BytesIO(b))
            paragraphs=[p.text for p in d.paragraphs if p.text.strip()]
            tables=[]
            for i,t in enumerate(d.tables):
                rows=[[c.text for c in r.cells] for r in t.rows]
                fn=save(json.dumps(rows,ensure_ascii=False).encode(),f"table_{i+1}.json")
                tables.append({"id":i+1,"rows":len(rows),"first_rows":rows[:4],"file":fn.name})
            save(b,"original_supplement.docx")
            save("\n".join(paragraphs).encode(),"supplement_paragraphs.txt")
            R["documents"].append({"source":u.split("?")[0],"role":role,"type":"docx","sha256":h,"bytes":len(b),"paragraph_preview":paragraphs[:16],"tables":tables})
        except Exception as e:R["requests"].append({"source":u.split("?")[0],"stop":"docx schema "+type(e).__name__})
    elif b.startswith(b"%PDF"):
        try:
            d=fitz.open(stream=b,filetype="pdf")
            t=d[0].get_text()
            # Only article identity, not digitization of plotted points.
            if "Sivault" not in t and "SIVAULT" not in t and "bats along a forest" not in t:
                R["requests"].append({"source":u.split("?")[0],"stop":"PDF identity requires review"});return
            pages=[]
            for i,p in enumerate(d):
                x=p.get_text()
                if re.search(r"Table\s*S2\.[13]|Appendix S1|mist.net|sampling effort|145°",x,re.I):
                    pages.append({"page":i+1,"table_heading":bool(re.search(r"Table\s*S2\.[13]",x,re.I)),"preview":x[:180]})
            save(b,"article.pdf");R["documents"].append({"source":u.split("?")[0],"role":role,"type":"pdf","sha256":h,"bytes":len(b),"pages":len(d),"first_page":t[:1600],"candidate_pages":pages,"visual_review_pending":True})
            d.close()
        except Exception as e:R["requests"].append({"source":u.split("?")[0],"stop":"PDF schema "+type(e).__name__})
    else:R["requests"].append({"source":u.split("?")[0],"stop":"not document bytes"})
# Read original Figshare archive already recovered in B60D. Census all stored workbook headers,
# including otherwise unused location/plot metadata; no new downloads.
zraw=(ROOT/"fruit.zip").read_bytes();req(sha(zraw)=="0d462ed4897f3797dc6f388bd93f174770c59bbb0764e653f2db5a71e724da4a","fruit archive")
with zipfile.ZipFile(io.BytesIO(zraw)) as z:
    req(z.testzip() is None,"archive CRC")
    for n in z.namelist():
        if not n.lower().endswith((".xlsx",".csv",".tsv",".txt",".r",".rmd",".kml",".kmz",".gpx",".geojson",".shp")):continue
        b=z.read(n);entry={"file":n,"bytes":len(b),"coordinate_candidates":[]}
        if n.lower().endswith(".xlsx"):
            try:
                w=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
                for sh in w:
                    # First 30 physical rows, all columns up to documented bound; include any metadata sheets.
                    first=list(sh.iter_rows(min_row=1,max_row=min(30,sh.max_row or 30),max_col=min(200,sh.max_column or 200),values_only=True))
                    hits=[]
                    for i,row in enumerate(first):
                        for j,v in enumerate(row):
                            if isinstance(v,str) and re.search(r"(^|[^a-z])(?:gps|latitude|longitude|easting|northing|coordinates?|lat|lon|long|utm)([^a-z]|$)",v,re.I):
                                hits.append({"row":i+1,"col":j+1,"text":v[:180],"context":[str(x)[:100] if x is not None else "" for x in row[max(0,j-2):j+4]]})
                    if hits or re.search("location|coordinate|gps|site|transect|map",sh.title,re.I):
                        entry["coordinate_candidates"].append({"sheet":sh.title,"rows":sh.max_row,"cols":sh.max_column,"hits":hits[:30],"header":[str(x)[:100] if x is not None else "" for x in (first[0] if first else [])][:50]})
                w.close()
            except Exception as e:entry["error"]=type(e).__name__
        elif n.lower().endswith((".csv",".tsv",".txt",".r",".rmd")):
            txt=b.decode("utf-8",errors="replace")
            hits=[{"line":i+1,"text":l[:300]} for i,l in enumerate(txt.splitlines()) if re.search(r"\b(gps|latitude|longitude|easting|northing|coordinates?|utm)\b",l,re.I)]
            if hits:entry["coordinate_candidates"]=hits[:30]
        else:entry["coordinate_candidates"]=[{"geospatial_file":True}]
        R["coordinate_audit"].append(entry)
# Official publisher supplement listed on its original article; public attachment URL only.
doi="10.1111/btp.13161"
pages=["https://onlinelibrary.wiley.com/doi/abs/"+doi,"https://www.entu.cas.cz/en/staff/profile/30135/"]
links={}
for u in pages:
    b=get(u,8_000_000)
    if not b:continue
    soup=BeautifulSoup(b,"html.parser")
    for a in soup.find_all("a",href=True):
        label=a.get_text(" ",strip=True);href=a["href"];v=urljoin(u,href)
        if ("btp13161-sup-0001-supinfo.docx" in href.lower() or "btp13161-sup-0001-supinfo.docx" in label.lower()):
            links[v]="publisher supplement"
        if "sivault_2022" in (label+" "+href).lower() and urlparse(v).hostname and urlparse(v).hostname.endswith(".cas.cz"):
            links[v]="author institution article"
# Standard publisher's attachment path with exact original listed filename.
links.setdefault("https://onlinelibrary.wiley.com/doi/suppl/"+doi+"/supinfo/btp13161-sup-0001-supinfo.docx","publisher listed attachment")
# Preprint supplementary landing page: follow actual labeled document links only.
u="https://www.biorxiv.org/content/10.1101/2022.02.17.480839v1.supplementary-material"
b=get(u,5_000_000)
if b:
    soup=BeautifulSoup(b,"html.parser")
    for a in soup.find_all("a",href=True):
        v=urljoin(u,a["href"])
        if urlparse(v).hostname in {"www.biorxiv.org","biorxiv.org"} and re.search(r"\.(docx|pdf|xlsx)(?:$|\?)",v,re.I) and re.search(r"supp|dc[0-9]|suppl",v+" "+a.get_text(" ",strip=True),re.I):
            links[v]="preprint supplementary"
for u,role in list(links.items())[:8]:
    b=get(u)
    if b:inspect(b,u,role)
R["coordinate_census"]={"files_inspected":len(R["coordinate_audit"]),"files_with_candidates":sum(bool(x["coordinate_candidates"]) for x in R["coordinate_audit"]),"note":"Header/metadata audit up to 30 rows per sheet; no exact coordinate assignment merely from a label. Distance_m is along-transect distance, not geographic position."}
R["status"]="DOCUMENTS_RECOVERED_TABLE_REVIEW_REQUIRED" if R["documents"] else "BAT_SOURCE_STOP"
(OUT/"result.json").write_text(json.dumps(R,ensure_ascii=False,indent=2))
brief={k:v for k,v in R.items() if k!="coordinate_audit"}
brief["coordinate_candidates"]=[x for x in R["coordinate_audit"] if x["coordinate_candidates"]]
print("B60J_RESULT",json.dumps(brief,ensure_ascii=False),flush=True)

"""V3A: retrieve exact publicly linked version-2 files and inspect schema only."""
import csv,hashlib,io,json,re
from collections import Counter
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urljoin,urlparse,unquote
import requests
OUT=Path("layered_v3a");OUT.mkdir(exist_ok=True)
LAND="https://reposit.haw-hamburg.de/handle/20.500.12738/19247.2"
FILES=["bat_activity_transects_EN.txt","analysis.R"]
R={"status":"START","protocol":"b28e2cb98410babd2ebf4df6eb6928f8e8100622","doi":"10.48441/41201.3385.2","landing":LAND,"scope":"paired detector-stratum source admission, not actual animal altitude"}
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print("V3A_STAGE",R["status"],flush=True)
class Links(HTMLParser):
    def __init__(self):
        super().__init__();self.urls=[];self.current=None
    def handle_starttag(self,tag,attrs):
        if tag=="a":
            self.current=[dict(attrs).get("href",""),""]
    def handle_data(self,data):
        if self.current is not None:self.current[1]+=data
    def handle_endtag(self,tag):
        if tag=="a" and self.current is not None:self.urls.append(self.current);self.current=None
def safe(url):
    p=urlparse(url)
    return p.scheme=="https" and p.hostname=="reposit.haw-hamburg.de"
def get(s,url,cap):
    if not safe(url):raise ValueError("unverified source host")
    with s.get(url,stream=True,timeout=(15,45),allow_redirects=True) as r:
        if not safe(r.url):raise ValueError("redirect host")
        r.raise_for_status();raw=bytearray()
        for b in r.iter_content(65536):
            raw.extend(b)
            if len(raw)>cap:raise ValueError("byte cap")
        return bytes(raw),r.url,r.headers.get("Content-Type","")
def decode(b):
    for enc in ["utf-8-sig","cp1252"]:
        try:return b.decode(enc),enc
        except UnicodeDecodeError:continue
    raise ValueError("encoding")
def main():
    s=requests.Session();s.headers["User-Agent"]="batter-layered-sdm-source-audit/3.0"
    R["status"]="LANDING";save();b,url,mime=get(s,LAND,2_000_000);t,_=decode(b);links=Links();links.feed(t)
    candidates={n:[] for n in FILES}
    for href,label in links.urls:
        u=urljoin(url,href)
        if not safe(u):continue
        for n in FILES:
            if n in unquote(u) or label.strip()==n:candidates[n].append(u)
    R["candidate_counts"]={k:len(set(v)) for k,v in candidates.items()}
    if any(len(set(v))!=1 for v in candidates.values()):
        R["status"]="PUBLIC_LINK_SUPPORT_STOP";save();return
    blobs={};R["files"]={}
    for n,uu in candidates.items():
        b,u,mime=get(s,uu[0],3_000_000)
        if not b or b.lstrip().startswith((b"<!DOCTYPE",b"<html",b"<HTML")):raise ValueError("source file signature")
        text,enc=decode(b);blobs[n]=text;R["files"][n]={"url":u,"sha256":hashlib.sha256(b).hexdigest(),"bytes":len(b),"encoding":enc,"mime":mime}
    R["status"]="SCHEMA";save()
    src=blobs[FILES[0]]
    dialect=csv.Sniffer().sniff(src[:12000],delimiters="\t;,")
    rows=list(csv.reader(io.StringIO(src),dialect,strict=True));head=rows.pop(0)
    if not head or len(set(head))!=len(head) or not all(len(x)==len(head) for x in rows):raise ValueError("rectangular schema")
    code=blobs["analysis.R"]
    groups={}
    for j,col in enumerate(head):
        v=[r[j].strip() for r in rows]
        cnt=Counter(v);missing=sum(n for k,n in cnt.items() if k.lower() in {"","na","nan","null"})
        info={"distinct":len(cnt),"missing":missing,"mentioned_in_author_code":bool(re.search(r"(?<![A-Za-z0-9_])"+re.escape(col)+r"(?![A-Za-z0-9_])",code))}
        # Only explicitly relevant categorical columns; never site IDs, coordinates, dates or raw records.
        if re.search(r"height|altitude|habitat|species|group|method|device|detector|effort|duration|drone|level",col,re.I) and not re.search(r"site|location|coord|date|time|id$|file|path",col,re.I) and len(cnt)<=30:
            info["category_counts"]=dict(cnt)
        groups[col]=info
    R["schema"]={"delimiter":dialect.delimiter,"rows":len(rows),"columns":head,"column_diagnostics":groups,"author_code_lines":len(code.splitlines())}
    R["status"]="SCHEMA_READY_REQUIRES_DESIGN_REVIEW";save()
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,reason=str(e)[:160] if isinstance(e,ValueError) else None);save();raise

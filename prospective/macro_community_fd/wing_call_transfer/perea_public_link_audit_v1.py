"""Inspect public publisher landing links and public R code, no auth bypass or model fits."""
import hashlib, json, pathlib, re
from html.parser import HTMLParser
from urllib.parse import urljoin, urlparse
import requests
OUT=pathlib.Path("perea_public_link_audit");OUT.mkdir(exist_ok=True)
REPORT=OUT/"report.json"
URL="https://datadryad.org/dataset/doi:10.5061/dryad.m0cfxpp9f"
NAME="sfMSOM_data_available.xlsx"
S=requests.Session()
S.headers["User-Agent"]="Public ecological data source audit (batter repository)"
report={"status":"SOURCE_STOP","attempts":[],"ecological_fit":False,"stage_C":"SOURCE_STOP","dataset":"10.5061/dryad.m0cfxpp9f"}
def save():
    REPORT.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
class Anchors(HTMLParser):
    def __init__(self): super().__init__();self.a=None;self.links=[]
    def handle_starttag(self,tag,attrs):
        if tag=="a": self.a=[dict(attrs),[]]
    def handle_data(self,data):
        if self.a: self.a[1].append(data)
    def handle_endtag(self,tag):
        if tag=="a" and self.a:
            self.links.append((self.a[0],"".join(self.a[1]).strip()));self.a=None
def request(url):
    r=S.get(url,timeout=30)
    r.raise_for_status()
    return r
save()
try:
    # Only follow a download link explicitly presented to an unauthenticated
    # ordinary visitor on the publisher's public page. Never guess routes,
    # solve challenges, add credentials, or retry a denied endpoint.
    r=request(URL);p=Anchors();p.feed(r.text)
    candidates=[]
    for attrs,t in p.links:
        if NAME.lower() in t.lower() or NAME.lower() in str(attrs.get("title","")).lower() or NAME.lower() in str(attrs.get("aria-label","")).lower():
            href=attrs.get("href","")
            link=urljoin(r.url,href)
            if href and href!="#" and not href.lower().startswith("javascript:") and urlparse(link).scheme=="https" and urlparse(link).hostname in {"datadryad.org","www.datadryad.org"}:
                candidates.append(link)
    candidates=sorted(set(candidates))
    report["attempts"].append({"source":"public Dryad landing","status":r.status_code,"matching_download_links":len(candidates)})
    if len(candidates)==1:
        link=candidates[0]
        if "/api/v2/files/3876672/download" in link: raise RuntimeError("same previously denied API; no retry")
        f=request(link)
        if not f.content.startswith(b"PK") or len(f.content)>2_000_000: raise ValueError("not advertised small XLSX file")
        # Use existing acquisition script's schema-only inspector without
        # executing its network attempts, by executing only definitions.
        import ast
        source=pathlib.Path("prospective/macro_community_fd/wing_call_transfer/perea_local_clutter_source_v1.py")
        tree=ast.parse(source.read_text())
        module=ast.Module(body=[n for n in tree.body if isinstance(n,(ast.Import,ast.ImportFrom,ast.Assign,ast.FunctionDef))],type_ignores=[])
        ns={}
        exec(compile(module,str(source),"exec"),ns)
        ns["inspect"](f.content,{"doi":"10.5061/dryad.m0cfxpp9f","method":"public landing link"})
        inspected=ns["report"]
        report.update(status=inspected["status"],workbook={k:inspected[k] for k in ["filename","sha256","md5","bytes","sheets"]})
        save()
except Exception as e:
    report["attempts"].append({"source":"public Dryad landing","error":type(e).__name__+": "+str(e)[:300]})
    save()
try:
    m=request("https://zenodo.org/api/records/14680637").json()
    assert "bat winter foraging habitat use in working forests" in m["metadata"]["title"].lower()
    fs=[f for f in m["files"] if f["key"]=="sfMSOM_winterbats.R"]
    assert len(fs)==1
    f=fs[0];b=request(f["links"]["self"]).content
    assert len(b)<1_000_000
    checksum=f.get("checksum","")
    assert checksum=="md5:"+hashlib.md5(b).hexdigest()
    code=b.decode("utf-8-sig")
    # Aggregate source evidence only; not raw observations or private metadata.
    lines=code.splitlines()
    patterns={"workbook_import":r"read_excel|read\.xlsx|read\.csv|read_xlsx",
              "clutter":r"clutter|nudds",
              "detection":r"det\.formula|det\.covs|det\.cov|det_formula|p\.formula",
              "occupancy":r"occ\.formula|occ\.covs|occ\.cov|occ_formula",
              "spatial_model":r"sfMsPGOcc|coords",
              "region_labels":r"landscape|state|region",
              "year":r"\byear\b"}
    hits={k:[i+1 for i,l in enumerate(lines) if re.search(p,l,re.I)] for k,p in patterns.items()}
    report["public_R_code"]={"filename":f["key"],"sha256":hashlib.sha256(b).hexdigest(),"md5":hashlib.md5(b).hexdigest(),"bytes":len(b),"lines":len(lines),"pattern_line_numbers":hits,"note":"Line patterns do not establish that private model inputs occur in the released workbook."}
except Exception as e:
    report["attempts"].append({"source":"Zenodo public R code","error":type(e).__name__+": "+str(e)[:300]})
save()
print("PEREA_PUBLIC_LINK_REPORT="+json.dumps(report,allow_nan=False),flush=True)

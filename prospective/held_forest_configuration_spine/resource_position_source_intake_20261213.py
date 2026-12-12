"""G18 public source intake, no inferred outcomes and no access bypass."""
from pathlib import Path
import csv, hashlib, io, json, re
from urllib.parse import urljoin, urlparse
import requests, openpyxl
from bs4 import BeautifulSoup
out=Path("output");out.mkdir(exist_ok=True)
receipt={"attempts":[],"sources":{}}
def fetch(url):
    try:
        r=requests.get(url,timeout=25)
        rec={"url":url,"status":r.status_code,"bytes":len(r.content),"final_url":r.url}
        receipt["attempts"].append(rec)
        return r.content if r.status_code==200 else None
    except requests.RequestException as e:
        receipt["attempts"].append({"url":url,"error":str(e)[:500]});return None
base="https://zenodo.org/records/7983208/files/"
for name,md5 in [("Paixaoetal2023_Drayad.xlsx","2eec6ca3e3f7a0cd6c6a8f275eac49b8"),("README.md","1fa7301f843a0be6a92e5a0708d658a2")]:
    b=fetch(base+name+"?download=1")
    if b is None:continue
    rec={"bytes":len(b),"md5":hashlib.md5(b).hexdigest(),"sha256":hashlib.sha256(b).hexdigest()}
    receipt["sources"][name]=rec
    if rec["md5"]!=md5:
        rec["status"]="checksum_mismatch";continue
    rec["status"]="checksum_pass"
    (out/name).write_bytes(b)
    if name.endswith(".xlsx"):
        w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        rec["sheets"]=[]
        for s in w:
            rows=[list(r) for r in s.values]
            # Schema and exact textual labels only; not a statistical fit.
            strings=sorted(set(str(x) for r in rows for x in r if isinstance(x,str) and 0<len(x)<=200))
            rec["sheets"].append({"name":s.title,"rows":len(rows),"columns":s.max_column,
              "first_rows":rows[:8],"text_labels":strings[:500],"text_label_count":len(strings)})
    else:
        t=b.decode("utf-8",errors="replace")
        rec["readme_keywords"]=[l[:500] for l in t.splitlines() if re.search("bat|chiropter|height|camera|effort|mammal|species|sheet",l,re.I)][:60]
# Locate the advertised supplement through the actual public article HTML only.
u="https://nph.onlinelibrary.wiley.com/doi/10.1111/nph.20075"
html=fetch(u)
if html:
    soup=BeautifulSoup(html,"html.parser")
    links=sorted(set(urljoin(u,a.get("href")) for a in soup.find_all("a",href=True)
                     if "nph20075-sup-0001-DatasetS1.csv".lower() in a.get("href").lower()))
    receipt["flower_advertised_links"]=links
    for link in links[:1]:
        if urlparse(link).scheme!="https" or not urlparse(link).hostname.endswith("wiley.com"):continue
        b=fetch(link)
        if not b:continue
        try:
            t=b.decode("utf-8-sig");rows=list(csv.reader(io.StringIO(t)))
            if len(rows)<20 or len(rows[0])<2 or any("<html" in x.lower() for x in rows[0]):raise ValueError("not source CSV")
            receipt["sources"]["DatasetS1.csv"]={"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"rows":len(rows),"header":rows[0],"first_rows":rows[:6]}
            (out/"DatasetS1.csv").write_bytes(b)
        except Exception as e:receipt["flower_parse_error"]=str(e)
(out/"receipt.json").write_text(json.dumps(receipt,default=str,indent=2)+"\n")
print("G18_INTAKE="+json.dumps(receipt,default=str,separators=(",",":")))

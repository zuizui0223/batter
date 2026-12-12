"""G20: source admission only. No outcome model or invented join."""
from pathlib import Path
import io,json,hashlib,zipfile,csv
import requests,openpyxl
out=Path("output");out.mkdir(exist_ok=True)
rec={"attempts":[],"files":[]}; remaining=15_000_000
def get(url,limit):
    try:
        with requests.get(url,timeout=(10,20),stream=True) as r:
            a={"url":url,"status":r.status_code,"final_url":r.url};rec["attempts"].append(a)
            if r.status_code!=200:return None
            b=bytearray()
            for chunk in r.iter_content(65536):
                b.extend(chunk)
                if len(b)>limit:a["stop"]="byte cap";return None
            a["bytes"]=len(b);return bytes(b)
    except requests.RequestException as e:
        rec["attempts"].append({"url":url,"error":str(e)[:300]});return None
def inspect(name,b):
    if name.lower().endswith((".xlsx",".xlsm")):
        w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        sheets=[]
        for s in w:
            rows=[list(r) for r in s.values]
            nonempty=[r for r in rows if any(x is not None for x in r)]
            sheets.append({"name":s.title,"rows":len(rows),"columns":s.max_column,"nonempty":len(nonempty),
               "preview":nonempty[:4]})
        return {"sheets":sheets}
    if name.lower().endswith((".csv",".tsv",".txt")):
        t=b.decode("utf-8-sig",errors="replace")
        if t.lstrip().lower().startswith(("<html","<!doctype")):raise ValueError("HTML")
        rows=list(csv.reader(io.StringIO(t),delimiter="\t" if name.endswith(".tsv") else ","))
        return {"rows":len(rows),"preview":rows[:4]}
    if name.lower().endswith(".zip"):
        z=zipfile.ZipFile(io.BytesIO(b));return {"members":[{"name":i.filename,"bytes":i.file_size} for i in z.infolist()]}
    return {"note":"unparsed format"}
for n in ["mec17150-sup-0001-TableS1.xlsx","mec17150-sup-0003-TableS3.xlsx","mec17150-sup-0004-TableS4.xlsx"]:
    url="https://onlinelibrary.wiley.com/doi/suppl/10.1111/mec.17150/supinfo/"+n
    b=get(url,500000)
    if b is not None:
        try:
            s=inspect(n,b);(out/n).write_bytes(b)
            rec["files"].append({"source":"Wiley","name":n,"sha256":hashlib.sha256(b).hexdigest(),"bytes":len(b),**s})
        except Exception as e:rec["attempts"][-1]["parse_error"]=str(e)
meta=get("https://api.figshare.com/v2/articles/19287614",500000)
if meta:
    d=json.loads(meta);rec["figshare"]={k:d.get(k) for k in ["id","title","doi","version","license","files"]}
    for f in d.get("files",[]):
        n=f["name"];size=f["size"]
        if size>remaining:continue
        if not f.get("downloadUrl"):continue
        b=get(f["downloadUrl"],min(remaining,size+1024))
        if b is None:continue
        md=hashlib.md5(b).hexdigest()
        expected=f.get("computed_md5") or f.get("supplied_md5")
        rec1={"source":"Figshare","name":n,"bytes":len(b),"md5":md,"expected_md5":expected,"sha256":hashlib.sha256(b).hexdigest(),"size_match":len(b)==size,"md5_match":md==expected}
        rec["files"].append(rec1)
        if not rec1["size_match"] or (expected and not rec1["md5_match"]):continue
        remaining-=len(b)
        (out/Path(n).name).write_bytes(b)
        try:rec1.update(inspect(n,b))
        except Exception as e:rec1["parse_error"]=str(e)
(out/"receipt.json").write_text(json.dumps(rec,indent=2,default=str)+"\n")
print("G20_INTAKE="+json.dumps(rec,default=str,separators=(",",":")))

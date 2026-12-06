"""One bounded official supplementary archive fallback, plus structure support check."""
import io, re, json, hashlib, zipfile, pathlib, statistics
import requests, openpyxl
out=pathlib.Path("/tmp/resource_access_recovery");out.mkdir(exist_ok=True)
receipt=[]
def get(u):
    r=requests.get(u,headers={"User-Agent":"batter-research-source-check/1.0","Accept":"*/*"},timeout=18)
    receipt.append({"url":u,"status":r.status_code,"bytes":len(r.content),"type":r.headers.get("content-type",""),"magic_hex":r.content[:12].hex()})
    return r.content if r.status_code==200 else b""
def workbook(raw,name):
    z=zipfile.ZipFile(io.BytesIO(raw));assert z.testzip() is None
    w=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    (out/name).write_bytes(raw)
    return w
base="https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41598-021-89660-z/MediaObjects/"
n1="41598_2021_89660_MOESM1_ESM.xlsx";n2="41598_2021_89660_MOESM2_ESM.xlsx"
raw=get(base+n1)
assert hashlib.sha256(raw).hexdigest()=="21b2934de8946658fa8e89949550541ab9176a966447ea8feb73fafdd0e4c280"
b=workbook(raw,n1)
rows=list(b["local"].values);h=rows[1];a=[dict(zip(h,row)) for row in rows[2:] if row[1] is not None and re.fullmatch(r".+_(mix|res)",str(row[1]))]
assert len(a)==42 and len({r["SiteID"] for r in a})==42
groups={}
for r in a:
    key,kind=r["SiteID"].rsplit("_",1)
    groups.setdefault(key,{})[kind]=r
assert len(groups)==21 and all(set(g)=={"mix","res"} for g in groups.values())
fields=["canOpenness","groundCover","shrubCover","treeCover1","treeCover2"]
summary={}
for f in fields:
    x=[float(r[f]) for r in a]
    dif=[float(g["mix"][f])-float(g["res"][f]) for g in groups.values()]
    summary[f]={"n":len(x),"min":min(x),"max":max(x),"mean":statistics.mean(x),"paired_mix_minus_res_mean":statistics.mean(dif),"positive":sum(d>0 for d in dif),"negative":sum(d<0 for d in dif),"ties":sum(d==0 for d in dif)}
# These are support descriptions only, not a new biological test.
result={"source1_hash":hashlib.sha256(raw).hexdigest(),"stands":len(a),"pairs":len(groups),"structure_support":summary}
# One official alternative for the missing supplement. This URL is the standard PMC article instance file path.
u="https://pmc.ncbi.nlm.nih.gov/articles/instance/8134465/bin/"+n2
try:
    raw=get(u)
    if raw.startswith(b"PK"):
        w=workbook(raw,n2)
        result["source2"]={"sha256":hashlib.sha256(raw).hexdigest(),"bytes":len(raw),"sheets":[{"name":s.title,"rows":s.max_row,"columns":s.max_column,"first_rows":[[str(v)[:150] if v is not None else None for v in r] for r in list(s.values)[:6]]} for s in w]}
except Exception as e:receipt.append({"url":u,"error":str(e)[:400]})
result["attempts"]=receipt
result["scope"]="paired vegetation support only; no response or prey invented"
(out/"receipt.json").write_text(json.dumps(result,ensure_ascii=False,indent=2))
print("RA2_RECEIPT "+json.dumps(result,ensure_ascii=False))

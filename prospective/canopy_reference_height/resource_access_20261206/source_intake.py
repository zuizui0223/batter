"""Bounded public-source intake. No biological fitting."""
import io, re, json, hashlib, zipfile, pathlib
import requests, openpyxl
out=pathlib.Path("/tmp/resource_access_intake")
out.mkdir(exist_ok=True)
receipt=[]
def get(url):
    r=requests.get(url,headers={"User-Agent":"batter-research-source-check/1.0 (academic public-data retrieval)","Accept":"*/*"},timeout=22)
    return r.status_code,r.content
def book(name,raw):
    z=zipfile.ZipFile(io.BytesIO(raw)); assert z.testzip() is None
    b=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    result=[]
    for w in b:
        rows=list(w.values); h=[]
        for i,row in enumerate(rows[:10]):
            h.append({"i":i+1,"cells":[str(v)[:120] if v is not None else None for v in row[:60]]})
        result.append({"sheet":w.title,"rows":len(rows),"columns":w.max_column,"first_rows":h})
    return {"file":name,"sha256":hashlib.sha256(raw).hexdigest(),"bytes":len(raw),"sheets":result}
base="https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41598-021-89660-z/MediaObjects/"
wanted=[f"41598_2021_89660_MOESM{i}_ESM.xlsx" for i in (1,2)]
found={}
# Public publisher links, then one official open-access archive fallback.
for name in wanted:
    url=base+name
    try:
        st,raw=get(url); row={"url":url,"status":st,"bytes":len(raw)}
        if st==200 and raw.startswith(b"PK"):
            d=book(name,raw);found[name]=d;row["workbook"]=d;(out/name).write_bytes(raw)
        receipt.append(row)
    except Exception as e:receipt.append({"url":url,"error":str(e)[:400]})
if len(found)<2:
    url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8134465/supplementaryFiles"
    try:
        st,raw=get(url);row={"url":url,"status":st,"bytes":len(raw)}
        if st==200 and raw.startswith(b"PK"):
            z=zipfile.ZipFile(io.BytesIO(raw));assert z.testzip() is None
            row["members"]=z.namelist()
            for name in wanted:
                if name in found: continue
                members=[s for s in z.namelist() if s.split("/")[-1]==name]
                if len(members)==1:
                    x=z.read(members[0]);d=book(name,x);found[name]=d;(out/name).write_bytes(x)
        receipt.append(row)
    except Exception as e:receipt.append({"url":url,"error":str(e)[:400]})
# Darras open repository metadata and exact public file IDs, no guessed filename path.
# Query once, with public endpoints only.
doi="10.5061/dryad.vq83bk3zm"
u="https://datadryad.org/api/v2/datasets/doi%3A"+doi
try:
    st,raw=get(u); rec={"url":u,"status":st,"bytes":len(raw)}
    if st==200:
        d=json.loads(raw);rec["links"]=d.get("_links")
        v=d.get("_links",{}).get("stash:version",{}).get("href")
        if isinstance(v,str) and re.fullmatch(r"/api/v2/versions/\d+",v):
            url="https://datadryad.org"+v+"/files"
            s,x=get(url);rec["file_list_status"]=s
            if s==200:
                z=json.loads(x);rec["files"]=[{k:r.get(k) for k in ("path","size","mimeType","_links")} for r in z.get("_embedded",{}).get("stash:files",[])]
    receipt.append(rec)
except Exception as e:receipt.append({"url":u,"error":str(e)[:400]})
data={"scope":"Original source workbook/schema and public metadata intake only, no fitting","france_workbooks":list(found.values()),"attempts":receipt}
(out/"receipt.json").write_text(json.dumps(data,ensure_ascii=False,indent=2))
for r in receipt:
    print("INTAKE_ATTEMPT "+json.dumps({k:v for k,v in r.items() if k!="workbook"},ensure_ascii=False))
for r in found.values():print("INTAKE_BOOK "+json.dumps(r,ensure_ascii=False))
print("INTAKE_COMPLETE "+json.dumps({"france_workbooks":len(found),"attempts":len(receipt)}))

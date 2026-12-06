"""B58T official source-only intake with byte/schema audit."""
import hashlib,io,json,sys,zipfile
from pathlib import Path
import requests,pandas as pd,openpyxl
O=Path(sys.argv[1]);O.mkdir(exist_ok=True,parents=True)
r={"stage":"B58T source-only","effect_scoring":False,"sources":{}}
def sha(b):return hashlib.sha256(b).hexdigest()
def get(url,cap=20000000):
    with requests.get(url,stream=True,timeout=(15,45),headers={"User-Agent":"research-source-audit/1.0","Accept":"*/*"}) as q:
        q.raise_for_status();b=bytearray()
        for c in q.iter_content(65536):
            b.extend(c)
            if len(b)>cap:raise ValueError("byte cap")
        return bytes(b)
def store(k,fn):
    try:r["sources"][k]=fn()
    except Exception as e:
        r["sources"][k]={"status":"SOURCE_STOP","error":type(e).__name__+": "+str(e)[:220]}
    (O/"receipt.json").write_text(json.dumps(r,indent=2,default=str))
    print("B58T_SOURCE",k,json.dumps(r["sources"][k],default=str)[:16000],flush=True)
def workbook(b):
    with zipfile.ZipFile(io.BytesIO(b)) as z:assert z.testzip() is None
    w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
    return {s.title:{"rows":s.max_row,"cols":s.max_column,"first_rows":[list(row) for row in s.iter_rows(min_row=1,max_row=min(5,s.max_row or 5),values_only=True)]} for s in w}
def plos():
    url="https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0153192.s001&type=supplementary"
    b=get(url);sch=workbook(b);(O/"Reuter2016_S1.xlsx").write_bytes(b)
    return {"status":"PASS","url":url,"sha256":sha(b),"bytes":len(b),"schema":sch}
def muchhala():
    url="https://nph.onlinelibrary.wiley.com/doi/suppl/10.1111/nph.20075/supinfo/nph20075-sup-0001-DatasetS1.csv"
    b=get(url,1000000)
    d=pd.read_csv(io.BytesIO(b))
    assert len(d)>10 and len(d.columns)>3 and not any("<html" in str(c).lower() for c in d.columns)
    (O/"Muchhala2024_S1.csv").write_bytes(b)
    return {"status":"PASS","url":url,"sha256":sha(b),"bytes":len(b),"rows":len(d),"columns":list(d),"sample":d.head(4).to_dict("records")}
def zen(record):
    a=json.loads(get("https://zenodo.org/api/records/"+str(record),2000000))
    assert a["id"]==record
    (O/f"zenodo_{record}.json").write_text(json.dumps(a,indent=2))
    return {"status":"CATALOGUE","doi":a.get("doi"),"title":a["metadata"].get("title"),"files":[{"key":f["key"],"size":f["size"],"checksum":f["checksum"],"link":f["links"].get("self")} for f in a["files"]]}
def diniz():
    b=get("https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6868384/supplementaryFiles")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        info=[{"file":f.filename,"size":f.file_size} for f in z.infolist()]
        for f in z.infolist():
            if f.filename.lower().endswith((".csv",".xlsx",".xls",".tsv",".txt")) and f.file_size<2000000:
                (O/("Diniz2019_"+Path(f.filename).name)).write_bytes(z.read(f.filename))
    return {"status":"CATALOGUE","sha256":sha(b),"files":info}
for k,fn in [("Reuter2016",plos),("Muchhala2024",muchhala),("Diniz2023_temporal",lambda:zen(7814619)),("Diniz2023_matching",lambda:zen(7567633)),("Diniz2019",diniz)]:
    store(k,fn)

"""Source-only census for author-published net experiment."""
import hashlib, json, urllib.request, zipfile, io, collections, math
from pathlib import Path
from openpyxl import load_workbook
OUT=Path("jdf29_net_intake");OUT.mkdir(exist_ok=True)
root="https://raw.githubusercontent.com/morceglo/Monofilament-nets-for-bats/26544837341795157bb7a7a2599228fc14d769e0/"
pins={"Nets.xlsx":"b92823fc6476537e55337612c0b091694b703401","Species.xlsx":"7e3aac925d912983aa446055496ccfa55fbf0a20"}
o={}
for name,pin in pins.items():
    with urllib.request.urlopen(urllib.request.Request(root+name,headers={"User-Agent":"Academic reproducibility audit"}),timeout=30) as r:
        b=r.read(2*1024**2+1);assert len(b)<=2*1024**2
    assert hashlib.sha1(("blob "+str(len(b))+"\0").encode()+b).hexdigest()==pin
    with zipfile.ZipFile(io.BytesIO(b)) as z:assert z.testzip() is None
    (OUT/name).write_bytes(b)
    wb=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
    x={"sha256":hashlib.sha256(b).hexdigest(),"git_blob":pin,"sheets":{}}
    for s in wb:
        rr=list(s.values);rr=[r for r in rr if any(v is not None for v in r)]
        # Headers, first five rows and nonempty distinct labels, no coordinates/identifiers emitted.
        # Authors' public workbook contains survey records, not private human records.
        h=[str(v) if v is not None else "" for v in rr[0]]
        cols=[]
        for i,c in enumerate(h):
            a=[r[i] if i<len(r) else None for r in rr[1:]]
            f=collections.Counter(str(v) for v in a if v is not None)
            cols.append({"index":i,"name":c,"nonempty":sum(f.values()),"unique":len(f),"levels":dict(f) if len(f)<=30 else None})
        x["sheets"][s.title]={"rows":len(rr),"header":h,"first5":[list(r) for r in rr[1:6]],"columns":cols}
    o[name]=x
(OUT/"receipt.json").write_text(json.dumps(o,indent=2,default=str))
print("NET_INTAKE_RECEIPT",json.dumps(o,default=str),flush=True)

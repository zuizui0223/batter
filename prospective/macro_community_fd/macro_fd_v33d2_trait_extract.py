"""V33d2: inspect pinned DOCX supplement and EuroBaTrait tables, no outcomes."""
import hashlib,io,json,zipfile
from pathlib import Path
import xml.etree.ElementTree as ET
import pandas as pd
import requests
OUT=Path("v33d2_source_inventory.json")
S=requests.Session()
MAX=40*1024**2
NS={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V33D2_INVENTORY="+json.dumps(o,allow_nan=False),flush=True)
def api(url):
    r=S.get(url,timeout=(20,60));r.raise_for_status();return r.json()
def download(f):
    size=int(f["size"]);assert size<=MAX
    # Figshare API file IDs identify public downloadable objects.
    url=f.get("downloadUrl") or f.get("download_url") or "https://figshare.com/ndownloader/files/"+str(f["id"])
    assert url.startswith("https://")
    with S.get(url,stream=True,timeout=(20,90)) as r:
        r.raise_for_status();b=bytearray()
        for x in r.iter_content(65536):
            b.extend(x);assert len(b)<=MAX
    assert len(b)==size
    raw=bytes(b)
    md5=hashlib.md5(raw).hexdigest()
    expected=f.get("computed_md5") or f.get("supplied_md5")
    assert expected and md5==expected
    return raw,{"id":f["id"],"name":f["name"],"bytes":len(raw),"md5":md5,"sha256":hashlib.sha256(raw).hexdigest()}
def docx(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None and sum(x.file_size for x in z.infolist())<30*1024**2
        root=ET.fromstring(z.read("word/document.xml"))
    tables=[]
    for i,t in enumerate(root.findall(".//w:tbl",NS)):
        rows=[]
        for tr in t.findall("w:tr",NS):
            rows.append([" ".join(x.text or "" for x in tc.findall(".//w:t",NS)).strip() for tc in tr.findall("w:tc",NS)])
        tables.append({"index":i,"rows":len(rows),"widths":sorted(set(map(len,rows))),"preview":rows[:8],"last":rows[-2:]})
        # Retain structured cells for transparent later mapping; source content is not modified.
        pd.DataFrame(rows).to_csv(f"v33d2_jung_table_{i}.csv",index=False,header=False)
    return tables
def tabular(name,raw):
    if name.lower().endswith(".xlsx"):
        x=pd.ExcelFile(io.BytesIO(raw))
        return {n:{"rows":len(d),"columns":list(map(str,d.columns)),"preview":d.head(4).fillna("").astype(str).iloc[:,:50].values.tolist()} for n in x.sheet_names for d in [pd.read_excel(x,sheet_name=n)]}
    sep="\t" if name.lower().endswith(".tsv") else ","
    d=pd.read_csv(io.BytesIO(raw),sep=sep,low_memory=False)
    return {"rows":len(d),"columns":list(map(str,d.columns)),"preview":d.head(4).fillna("").astype(str).iloc[:,:50].values.tolist()}
def inspect_euro(o):
    a=api("https://api.figshare.com/v2/articles/21777161/versions/1")
    o.update(title=a.get("title"),doi=a.get("doi"),version=a.get("version"),files=[])
    assert "bat" in a["title"].lower()
    for f in a.get("files",[]):
        item={k:f.get(k) for k in ("id","name","size","computed_md5")};o["files"].append(item)
        if not f["name"].lower().endswith((".zip",".xlsx",".csv",".tsv")) or int(f["size"])>MAX:continue
        try:
            raw,rec=download(f);item["verified"]=rec
            if f["name"].lower().endswith(".zip"):
                with zipfile.ZipFile(io.BytesIO(raw)) as z:
                    assert sum(i.file_size for i in z.infolist())<100*1024**2
                    item["members"]=[{"name":i.filename,"size":i.file_size} for i in z.infolist()]
                    item["tables"]={}
                    for i in z.infolist():
                        if i.filename.lower().endswith((".csv",".tsv",".xlsx")) and any(k in i.filename.lower() for k in ("taxon","trait","forag","climat","diet","morph","acoustic","roost")) and i.file_size<MAX:
                            try:item["tables"][i.filename]=tabular(i.filename,z.read(i))
                            except Exception as e:item["tables"][i.filename]={"error_type":type(e).__name__}
            else:item["tables"]=tabular(f["name"],raw)
        except Exception as e:item["error_type"]=type(e).__name__
    o["status"]="INVENTORY_COMPLETE"
def main():
    o={"status":"START","scope":"source admission only; no ecological outcomes or labels fitted","sources":{}}
    for name in ("jung_threlfall","eurobatrait"):
        rec={};o["sources"][name]=rec
        try:
            if name=="jung_threlfall":
                a=api("https://api.figshare.com/v2/articles/6931133/versions/1")
                rec.update(title=a["title"],doi=a["doi"])
                f=[f for f in a["files"] if f["id"]==12702617];assert len(f)==1
                raw,meta=download(f[0]);assert meta["md5"]=="3b78ecb59c913ced6a08b72f87620a40"
                rec["verified"]=meta;rec["tables"]=docx(raw);rec["status"]="INSPECTED"
            else:inspect_euro(rec)
        except Exception as e:rec["status"]="STOP";rec["error_type"]=type(e).__name__;rec["message"]=str(e)[:200]
        save(o)
    o["status"]="COMPLETE";save(o)
if __name__=="__main__":main()

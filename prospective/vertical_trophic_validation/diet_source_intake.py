"""Acquire independent dietary sources, with verified publisher identity, license and file hashes.
No ecological outcomes or diet-weight inference. Source admission only."""
import hashlib, json, re
from pathlib import Path
from urllib.parse import urlparse
import requests
OUT=Path("diet_source_receipt")
OUT.mkdir(exist_ok=True)
R={"status":"START","sources":{}}
CAP=35*1024**2
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2)+"\n")
def get(url, cap, rec):
    with requests.get(url,timeout=(15,45),stream=True) as r:
        rec.setdefault("requests",[]).append({"url":url,"status":r.status_code,"final_host":urlparse(r.url).hostname})
        r.raise_for_status()
        assert urlparse(r.url).scheme=="https"
        b=bytearray()
        for c in r.iter_content(65536):
            b.extend(c)
            if len(b)>cap: raise ValueError("byte cap")
        return bytes(b)
def license_ok(s):
    return bool(re.search(r"\bCC\s*(?:BY(?:\s*4\.0)?|0)\b|Creative Commons Attribution",s,re.I)) and not bool(re.search(r"\b(?:NC|ND|SA)\b|NonCommercial|NoDerivatives|ShareAlike",s,re.I))
def store(name, data, meta, rec, expected=None):
    assert Path(name).name==name and name not in {"",".","..","receipt.json"}
    md5=hashlib.md5(data).hexdigest()
    if expected: assert md5==expected.lower(),"source MD5 mismatch"
    assert len(data)==int(meta["size"]),"source size mismatch"
    p=OUT/rec["key"];p.mkdir(exist_ok=True)
    (p/name).write_bytes(data)
    rec.setdefault("files",[]).append({"name":name,"bytes":len(data),"sha256":hashlib.sha256(data).hexdigest(),"md5":md5,"publisher_md5_verified":bool(expected)})
def figshare(rec):
    j=json.loads(get("https://api.figshare.com/v2/articles/21777161",3*1024**2,rec))
    assert j["id"]==21777161 and str(j["doi"]).startswith("10.6084/m9.figshare.21777161")
    lic=j.get("license") or {}
    rec["metadata"]={k:j.get(k) for k in ("title","doi","version","published_date","license")}
    assert "EuroBaTrait" in j["title"] or "trait" in j["title"].lower()
    assert license_ok(str(lic.get("name",""))),"license not admitted"
    files=j["files"]
    rec["inventory"]=[{k:f.get(k) for k in ("id","name","size","computed_md5","supplied_md5","is_link_only")} for f in files]
    # Include diet, taxon, trait description and reference tables, or an exact archive containing them.
    # If the publisher uses a single workbook/archive, retain it. Exclude unrelated large files.
    selected=[f for f in files if re.search(r"diet|taxon|trait.description|trait.reference|readme|eurobat|\.zip$|\.xlsx$",f["name"],re.I)]
    if not selected and len(files)==1: selected=files
    assert selected,"no relevant candidate files"
    assert sum(int(f["size"]) for f in selected)<=CAP,"selected inventory too large"
    for f in selected:
        assert not f.get("is_link_only") and f["size"]>0
        u=f.get("downloadUrl") or f.get("download_url")
        assert urlparse(u).hostname in {"figshare.com","api.figshare.com","ndownloader.figshare.com","rs.figshare.com"}
        b=get(u,int(f["size"]),rec)
        store(f["name"],b,f,rec,f.get("computed_md5") or f.get("supplied_md5"))
    rec["status"]="BYTES_READY_SCHEMA_REVIEW"
def zenodo(rec):
    j=json.loads(get("https://zenodo.org/api/records/3610756",4*1024**2,rec))
    md=j["metadata"]
    assert j["id"]==3610756 and (md.get("doi")=="10.5281/zenodo.3610756" or j.get("doi")=="10.5281/zenodo.3610756")
    lic=md.get("license",{})
    rec["metadata"]={"title":md.get("title"),"doi":md.get("doi"),"license":lic}
    rec["inventory"]=[{k:f.get(k) for k in ("key","size","checksum")} for f in j.get("files",[])]
    ls=str(lic.get("id","")) if isinstance(lic,dict) else str(lic)
    assert ls.lower() in {"cc-by-4.0","cc0-1.0","cc-by-3.0"},"license not admitted"
    # Inventory only: identify quantitative diet incidence files by actual metadata before downloading.
    rec["status"]="INVENTORY_READY_REQUIRES_FILE_SELECTION"
def main():
    for key,fn in [("eurobatrait",figshare),("alberdi2020",zenodo)]:
        rec={"key":key,"status":"START"};R["sources"][key]=rec;save()
        try: fn(rec)
        except Exception as e:
            rec["status"]="SOURCE_STOP";rec["error"]=f"{type(e).__name__}: {str(e)[:300]}"
        save()
    R["status"]="COMPLETE_SOURCE_AUDIT_ONLY";save()
    print(json.dumps({k:v["status"] for k,v in R["sources"].items()}),flush=True)
if __name__=="__main__": main()

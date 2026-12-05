"""MD3E original public supplement intake; no model fit or coordinate reconstruction."""
import sys, io, csv, json, hashlib, zipfile
from pathlib import Path
import requests, openpyxl
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
R={"status":"START","sources":{},"no_fit":True}
MAX=80_000_000
def get(url):
    with requests.get(url,stream=True,timeout=(15,45)) as resp:
        resp.raise_for_status();chunks=[];n=0
        for b in resp.iter_content(1024*1024):
            n+=len(b)
            if n>MAX:raise ValueError("size cap")
            chunks.append(b)
        return b"".join(chunks)
def checksum(b):return hashlib.sha256(b).hexdigest()
def schema(name,b,depth=0):
    suffix=Path(name).suffix.lower();d={"name":name,"bytes":len(b),"sha256":checksum(b)}
    if suffix==".xlsx":
        w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        sheets=[]
        for s in w:
            preview=[]
            # First rows: headers only for schema discovery; retain first 4 nonblank rows
            # excluding numeric fields, which could contain site coordinates.
            for row in s.iter_rows(min_row=1,max_row=min(4,s.max_row),values_only=True):
                preview.append([str(x)[:180] if isinstance(x,str) else None for x in row[:100]])
            sheets.append({"sheet":s.title,"rows":s.max_row,"columns":s.max_column,"text_header_preview":preview})
        d["sheets"]=sheets;w.close()
    elif suffix in (".csv",".tsv",".txt"):
        try:
            t=b.decode("utf-8-sig")
        except UnicodeDecodeError:t=b.decode("latin1")
        lines=t.splitlines()
        d["line_count"]=len(lines);d["header"]=lines[0][:3500] if lines else ""
    elif suffix==".zip" and depth<1:
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            if z.testzip() is not None:raise ValueError("ZIP CRC")
            members=[x for x in z.infolist() if not x.is_dir()]
            if sum(x.file_size for x in members)>MAX*3:raise ValueError("uncompressed cap")
            d["members"]=[schema(x.filename,z.read(x),depth+1) if Path(x.filename).suffix.lower() in (".csv",".tsv",".xlsx",".txt") and x.file_size<MAX else {"name":x.filename,"bytes":x.file_size} for x in members]
    return d
def save():
    (out/"intake.json").write_text(json.dumps(R,indent=2,ensure_ascii=False)+"\n")
    print("MD3E_INTAKE",json.dumps({k:v.get("status") for k,v in R["sources"].items()}),flush=True)
def zenodo(label,rid):
    r=R["sources"][label]={"record":rid,"status":"START"}
    try:
        m=json.loads(get("https://zenodo.org/api/records/"+str(rid)))
        r["title"]=m["metadata"]["title"];r["doi"]=m.get("doi");r["license"]=m["metadata"].get("license")
        r["file_inventory"]=[{"name":x["key"],"size":x["size"],"checksum":x.get("checksum")} for x in m["files"]]
        r["files"]=[]
        for f in m["files"]:
            if f["size"]>MAX or Path(f["key"]).suffix.lower() not in (".xlsx",".csv",".tsv",".zip",".txt",".rdata",".rds",".r",".rmd"):
                continue
            try:
                b=get(f["links"]["self"])
                if len(b)!=f["size"]:raise ValueError("size mismatch")
                if f.get("checksum","").startswith("md5:") and hashlib.md5(b).hexdigest()!=f["checksum"][4:]:raise ValueError("md5 mismatch")
                d=schema(f["key"],b);r["files"].append(d)
                # Only exact public originals with explicit reusable license are exported.
                lic=str(r["license"]).lower()
                if "cc-by" in lic or "cc0" in lic or "mit" in lic:
                    dest=out/label;dest.mkdir(exist_ok=True)
                    (dest/Path(f["key"]).name).write_bytes(b)
            except Exception as e:r["files"].append({"name":f["key"],"stop":str(e)[:500]})
        r["status"]="INSPECTED" if any("sha256" in f for f in r["files"]) else "FILE_STOP"
    except Exception as e:r.update(status="SOURCE_STOP",error=str(e)[:500])
    save()
r=R["sources"]["chiroxingu"]={"doi":"10.1002/ece3.11392","status":"START","attempts":[]}
for url in ["https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11150423/supplementaryFiles",
            "https://onlinelibrary.wiley.com/doi/suppl/10.1002/ece3.11392/supinfo/ece311392-sup-0001-TableS1-S3.xlsx"]:
    try:
        b=get(url)
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            if z.testzip() is not None:raise ValueError("CRC")
            if "supplementaryFiles" in url:
                r["archive_sha256"]=checksum(b)
                r["inventory"]=[{"name":x.filename,"bytes":x.file_size} for x in z.infolist()]
                names=[n for n in z.namelist() if n.lower().endswith(".xlsx") and ("11392" in n.lower())]
                if len(names)!=1:raise ValueError("no unique supplemental workbook")
                b=z.read(names[0]);name=Path(names[0]).name
            else:name="ece311392-sup-0001-TableS1-S3.xlsx"
        d=schema(name,b)
        if "sheets" not in d:raise ValueError("not workbook")
        r.update(status="INSPECTED",workbook=d,source_url=url)
        # Article CC BY; preserve exact supporting table bytes in artifact.
        p=out/"chiroxingu";p.mkdir(exist_ok=True);(p/name).write_bytes(b)
        break
    except Exception as e:r["attempts"].append({"url":url,"stop":str(e)[:500]})
if r["status"]!="INSPECTED":r["status"]="SOURCE_STOP"
save()
zenodo("guyana",10040900)
zenodo("cerrado",7814619)
R["status"]="SOURCE_INTAKE_COMPLETE";save()

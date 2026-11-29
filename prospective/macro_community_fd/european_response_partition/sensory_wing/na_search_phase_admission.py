"""Acquire publisher supplement, inventory and extract table 3 without ecological scoring."""
from pathlib import Path
import io, hashlib, json, zipfile, csv, re, os
import xml.etree.ElementTree as ET
import requests
OUT=Path("na_search_phase")
OUT.mkdir(exist_ok=True)
URL="https://media.springernature.com/original/springer-static/esm/art%3A10.1186%2Fs12862-024-02231-4/MediaObjects/12862_2024_2231_MOESM1_ESM.docx"
EPMC="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11017568/supplementaryFiles"
NAME="12862_2024_2231_MOESM1_ESM.docx"
W={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
R={"status":"START","doi":"10.1186/s12862-024-02231-4","attempts":[]}
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,ensure_ascii=False)+"\n")
    print("NA_ADMISSION",json.dumps(R,ensure_ascii=False),flush=True)
def get(u):
    rec={"url":u};R["attempts"].append(rec)
    try:
        with requests.get(u,timeout=(15,45),stream=True,headers={"User-Agent":"batter-research/1.0"}) as resp:
            rec.update(status=resp.status_code,content_type=resp.headers.get("content-type"),final_url=resp.url)
            resp.raise_for_status()
            data=bytearray()
            for c in resp.iter_content(65536):
                data.extend(c)
                if len(data)>25_000_000:raise ValueError("file size cap")
        rec.update(bytes=len(data),sha256=hashlib.sha256(data).hexdigest())
        return bytes(data)
    except Exception as e:rec["error"]=type(e).__name__+": "+str(e)[:300];return None
def docx(data):
    if data is None or not zipfile.is_zipfile(io.BytesIO(data)):raise ValueError("not a ZIP")
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        if z.testzip() is not None:raise ValueError("CRC fail")
        if "word/document.xml" in z.namelist():return data
        candidates=[n for n in z.namelist() if Path(n).name.lower()==NAME.lower()]
        if len(candidates)!=1:raise ValueError("publisher file missing from public supplementary archive")
        b=z.read(candidates[0])
        with zipfile.ZipFile(io.BytesIO(b)) as d:
            assert "word/document.xml" in d.namelist() and d.testzip() is None
        return b
def text(e):return " ".join("".join(t.itertext()).strip() for t in e.findall(".//w:t",W)).strip()
def main():
    data=None
    for u in (URL,EPMC):
        b=get(u)
        try:data=docx(b);break
        except Exception as e:R["attempts"][-1]["container_error"]=str(e)[:300]
    if data is None:R["status"]="STOP_SOURCE";save();return
    R["document_sha256"]=hashlib.sha256(data).hexdigest()
    R["document_bytes"]=len(data)
    with zipfile.ZipFile(io.BytesIO(data)) as z:root=ET.fromstring(z.read("word/document.xml"))
    body=root.find("w:body",W)
    last=[];tables=[];matches=[]
    for child in body:
        if child.tag.endswith("}p"):
            txt=text(child)
            if txt:last=(last+[txt[:240]])[-3:]
        elif child.tag.endswith("}tbl"):
            rows=[[text(c) for c in tr.findall("w:tc",W)] for tr in child.findall("w:tr",W)]
            idx=len(tables)+1
            tables.append({"index":idx,"rows":len(rows),"header_preview":rows[:2],"preceding":last.copy(),"widths":sorted(set(map(len,rows)))})
            if len(rows)>=300:matches.append((idx,rows))
            last=[]
    R["tables"]=tables
    if len(matches)!=1:R["status"]="STOP_TABLE_SCHEMA";save();return
    idx,rows=matches[0];R["candidate"]={"index":idx,"rows":len(rows)}
    with (OUT/"candidate_table.csv").open("w",newline="",encoding="utf-8") as f:csv.writer(f).writerows(rows)
    # Audit exact name coverage only; no column names or units inferred.
    points_url="https://raw.githubusercontent.com/zuizui0223/batter/92c2da43a2769980af4dfd2bb3fc7843fe259b9a/prospective/macro_community_fd/batamp_response_partition/results/point.csv"
    pts=get(points_url)
    if pts is not None and hashlib.sha256(pts).hexdigest()=="0ffa63d7e205d3a839cc0075ab80f24afce0376d376ce431c890b6be387f5631":
        names=[r["species"] for r in csv.DictReader(io.StringIO(pts.decode()))]
        norm=lambda x:" ".join(x.replace("_"," ").split()).casefold()
        nset={norm(x):x for x in names};covered={}
        for ri,row in enumerate(rows):
            for ci,cell in enumerate(row):
                if norm(cell) in nset:covered.setdefault(nset[norm(cell)],[]).append([ri,ci])
        R["exact_na_name_matches"]=covered;R["unmatched_na"]=sorted(set(names)-set(covered))
    else:R["na_name_check"]="STOP_POINT_HASH"
    R["status"]="TABLE_EXTRACTED_UNVALIDATED";save()
if __name__=="__main__":
    try:main()
    except Exception as e:R["status"]="STOP";R["error"]=type(e).__name__+": "+str(e)[:400];save();raise

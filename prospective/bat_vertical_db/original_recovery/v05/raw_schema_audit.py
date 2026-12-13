#!/usr/bin/env python3
"""Audit publisher supplementary sheets and public repository metadata; no outcomes or ecological models."""
import concurrent.futures, hashlib, io, json, re, urllib.parse, urllib.request, urllib.error, zipfile
from pathlib import Path
import xml.etree.ElementTree as ET
OUT=Path("raw_schema_receipt");OUT.mkdir(exist_ok=True)
ROOT="https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41598-021-89660-z/MediaObjects/"
ns={"m":"http://schemas.openxmlformats.org/spreadsheetml/2006/main","r":"http://schemas.openxmlformats.org/officeDocument/2006/relationships"}
def get(url,cap=20_000_000,post=None):
    rq=urllib.request.Request(url,data=json.dumps(post).encode() if post else None,headers={"User-Agent":"BatVerticalDB source audit (research)","Accept":"*/*",**({"Content-Type":"application/json"} if post else {})})
    with urllib.request.urlopen(rq,timeout=22) as f:
        b=f.read(cap+1)
        if len(b)>cap: raise ValueError("bounded download cap exceeded")
        return b,f.geturl(),f.headers.get("Content-Type","")
def workbook(b):
    result=[]
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        bad=z.testzip()
        if bad: raise ValueError("ZIP CRC failed "+bad)
        wb=ET.fromstring(z.read("xl/workbook.xml"))
        rel=ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rels={x.attrib["Id"]:x.attrib["Target"] for x in rel}
        ss=[]
        if "xl/sharedStrings.xml" in z.namelist():
            ss=["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("m:si",ns)]
        for s in wb.findall("m:sheets/m:sheet",ns):
            target=rels[s.attrib["{"+ns["r"]+"}id"]]
            name=target.lstrip("/") if target.startswith("/") else "xl/"+target
            sh=ET.fromstring(z.read(name))
            rows=sh.findall("m:sheetData/m:row",ns)
            def cell(x):
                v=x.find("m:v",ns)
                if x.attrib.get("t")=="s" and v is not None:return ss[int(v.text)]
                if x.attrib.get("t")=="inlineStr":return "".join(x.find("m:is",ns).itertext())
                return v.text if v is not None else ""
            # Save first rows and actual column labels for review; no full data export.
            header=[{"row":x.attrib.get("r"),"cells":[{"address":a.attrib.get("r"),"value":cell(a)} for a in x.findall("m:c",ns) if cell(a)!=""][:100]} for x in rows[:4]]
            result.append({"sheet":s.attrib["name"],"dimension":(sh.find("m:dimension",ns).attrib.get("ref") if sh.find("m:dimension",ns) is not None else None),"xml_rows":len(rows),"first_rows":header})
    return result
def supplement(i):
    u=ROOT+f"41598_2021_89660_MOESM{i}_ESM.xlsx";r={"source":f"France_sup{i}","url":u}
    try:
        b,final,ct=get(u);r.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),final_url=final,content_type=ct)
        r["sheets"]=workbook(b)
    except Exception as e:r["error"]=type(e).__name__+": "+str(e)[:200]
    return r
def figshare():
    u="https://api.figshare.com/v2/articles/search";r={"source":"Figshare_public_Andreozzi_search","url":u,"search":"redwood bat activity"}
    try:
        b,f,ct=get(u,8_000_000,{"search_for":"redwood bat activity","limit":100});j=json.loads(b);r["returned"]=len(j);r["records"]=[{k:x.get(k) for k in ("id","title","doi","url_public_html","published_date","defined_type_name")} for x in j]
    except Exception as e:r["error"]=type(e).__name__+": "+str(e)[:200]
    return r
def dryad(d):
    u="https://datadryad.org/api/v2/datasets/"+urllib.parse.quote("doi:"+d,safe="");r={"source":"Dryad_existing_"+d,"url":u}
    try:
        b,f,ct=get(u,3_000_000);j=json.loads(b);r["title"]=j.get("title");r["links"]=j.get("_links")
    except Exception as e:r["error"]=type(e).__name__+": "+str(e)[:200]
    return r
def zenodo():
    u="https://zenodo.org/api/records/4265167";r={"source":"Zenodo_existing_Nouragues","url":u}
    try:
        b,f,ct=get(u,5_000_000);j=json.loads(b);r["title"]=j.get("metadata",{}).get("title");r["files"]=[{k:x.get(k) for k in ("key","size","checksum")} for x in j.get("files",[])]
    except Exception as e:r["error"]=type(e).__name__+": "+str(e)[:200]
    return r
tasks=[(supplement,1),(supplement,2),(dryad,"10.5061/dryad.cjsxksn6m"),(dryad,"10.5061/dryad.0vt4b8h2d"),(lambda _:zenodo(),None),(lambda _:figshare(),None)]
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex: rr=list(ex.map(lambda x:x[0](x[1]),tasks))
(OUT/"SCHEMA_RECEIPT.json").write_text(json.dumps(rr,ensure_ascii=False,indent=2)+"\n")
for r in rr: print("RAW_SCHEMA_RECEIPT "+json.dumps(r,ensure_ascii=False)[:28000],flush=True)

import concurrent.futures, hashlib,json,re,subprocess,urllib.request,urllib.error
from pathlib import Path
ROOT=Path(__file__).resolve().parent
OUT=Path("recovery_receipt");OUT.mkdir(exist_ok=True)
CFG=json.loads((ROOT/"sources.json").read_text())
TMP=Path("/tmp/bat_original_recovery");TMP.mkdir(exist_ok=True)
def get(url,maxbytes=35_000_000):
    req=urllib.request.Request(url,headers={"User-Agent":"BatVerticalDB academic source metadata audit/0.3","Accept":"*/*"})
    with urllib.request.urlopen(req,timeout=24) as f:
        b=f.read(maxbytes+1)
        if len(b)>maxbytes: raise ValueError("size cap")
        return b,f.geturl(),f.headers.get("Content-Type","")
def pdf_probe(b,source):
    if not b.startswith(b"%PDF"): return {"pdf":False}
    p=TMP/(source+".pdf");p.write_bytes(b)
    r=subprocess.run(["pdftotext","-layout",str(p),"-"],capture_output=True,timeout=35)
    if r.returncode: return {"pdf":True,"text_error":r.stderr.decode(errors="replace")[:180]}
    s=r.stdout.decode(errors="replace")
    pages=s.split("\f")
    tables=[]
    for i,page in enumerate(pages):
        lines=page.splitlines()
        for j,line in enumerate(lines):
            if re.search(r"\b(?:table|tab\.|cuadro|tabela)\s*[1-9]\d?\b",line,re.I) and not re.search(r"\b(?:see|in|from|shown in|as in)\s+table\b",line,re.I):
                tables.append({"page":i+1,"line":line.strip()[:150]})
    # Only record table locator and layout geometry, not full copyrighted text.
    return {"pdf":True,"pages":len([x for x in pages if x.strip()]),"text_chars":len(s),"table_locators":tables[:45]}
def zen(z):
    source=z["source"];u="https://zenodo.org/api/records/"+str(z["id"])
    ret={"source":source,"record_id":z["id"],"url":u}
    try:
        b,final,typ=get(u,3_000_000);j=json.loads(b);m=j.get("metadata",{})
        ret.update(title=m.get("title"),doi=m.get("doi"),license=m.get("license"),resource_type=m.get("resource_type"),related_identifiers=m.get("related_identifiers"),files=[])
        for k,f in enumerate(j.get("files",[])[:8]):
            rec={"key":f.get("key"),"size":f.get("size"),"checksum":f.get("checksum"),"link":(f.get("links") or {}).get("self")}
            if rec["link"] and (rec["key"] or "").lower().endswith((".pdf",".csv",".tsv",".xlsx",".xls",".zip",".rar")) and (rec["size"] or 0)<=35_000_000:
                try:
                    bb,final,ct=get(rec["link"]);rec["sha256"]=hashlib.sha256(bb).hexdigest();rec["bytes"]=len(bb)
                    if bb.startswith(b"%PDF"):
                        try:rec.update(pdf_probe(bb,source+str(k)))
                        except FileNotFoundError:rec["pdf_probe_pending"]="pdftotext unavailable; inspect local licensed copy"
                    # Preserve only openly licensed source files in the output artifact; no
                    # copyrighted or ambiguous-rights PDFs re-uploaded.
                    lic=m.get("license") or {}; lid=(lic.get("id","") if isinstance(lic,dict) else str(lic)).lower()
                    if lid in ("cc0-1.0","cc-by-4.0","cc-by-3.0","cc-by-sa-4.0","cc-by-sa-3.0","other-open"):
                        if lid!="other-open":
                            safe=Path(rec["key"]).name
                            folder=OUT/"open_files"/source;folder.mkdir(parents=True,exist_ok=True)
                            (folder/safe).write_bytes(bb);rec["artifact_path"]=str(folder/safe)
                except Exception as e:rec["file_error"]=str(e)[:200]
            ret["files"].append(rec)
    except Exception as e:ret["error"]=type(e).__name__+": "+str(e)[:250]
    return ret
def direct(x):
    ret=dict(x)
    try:
        b,final,ct=get(x["url"]);ret.update(final_url=final,content_type=ct,bytes=len(b),sha256=hashlib.sha256(b).hexdigest());ret.update(pdf_probe(b,x["source"]))
    except Exception as e:ret["error"]=type(e).__name__+": "+str(e)[:250]
    return ret
def discover(x):
    ret=dict(x)
    try:
        b,final,ct=get(x["url"],5_000_000);j=json.loads(b);ret["sha256"]=hashlib.sha256(b).hexdigest()
        if x["source"]=="Andreozzi":
            ret["count"]=j.get("meta",{}).get("total");ret["records"]=[{"doi":y.get("id"),"titles":y.get("attributes",{}).get("titles"),"url":y.get("attributes",{}).get("url"),"types":y.get("attributes",{}).get("types")} for y in j.get("data",[])]
        else:
            ret["keys"]=list(j);ret["links"]={k:v for k,v in j.items() if re.search("file|link|url|identifier",k,re.I)}
    except Exception as e:ret["error"]=type(e).__name__+": "+str(e)[:250]
    return ret
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
    results=list(ex.map(lambda z:z[0](z[1]),[(zen,x) for x in CFG["zenodo"]]+[(direct,x) for x in CFG["direct"]]+[(discover,x) for x in CFG["discovery"]]))
(OUT/"source_receipts.json").write_text(json.dumps(results,ensure_ascii=False,indent=2))
for r in results: print("SOURCE_RECEIPT "+json.dumps(r,ensure_ascii=False)[:20000],flush=True)

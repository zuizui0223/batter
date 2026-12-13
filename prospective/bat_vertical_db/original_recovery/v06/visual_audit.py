import hashlib,json,urllib.request,concurrent.futures
from pathlib import Path
import fitz
ROOT=Path(__file__).resolve().parent;out=Path("table_audit");out.mkdir(exist_ok=True)
def run(s):
    r=dict(s)
    try:
        req=urllib.request.Request(s["url"],headers={"User-Agent":"Academic data provenance audit BatVerticalDB"})
        with urllib.request.urlopen(req,timeout=30) as f:
            b=f.read(45_000_001);r["final_url"]=f.geturl()
        if len(b)>45_000_000: raise ValueError("size cap")
        if not b.startswith(b"%PDF"):raise ValueError("not PDF")
        r["sha256"]=hashlib.sha256(b).hexdigest();r["bytes"]=len(b)
        d=fitz.open(stream=b,filetype="pdf");r["page_count"]=len(d)
        r["table_pages"]=[]
        for i in s["pages"]:
            if i>=len(d):continue
            p=d[i];name=s["source"]+"_p"+str(i)+".png"
            p.get_pixmap(matrix=fitz.Matrix(1.65,1.65),alpha=False).save(out/name)
            r["table_pages"].append({"page":i,"image":name})
        # Record table and methods locations, not full text or PDF.
        r["locators"]=[]
        for i,p in enumerate(d):
            for line in p.get_text().splitlines():
                if __import__('re').search(r"(?i)^\s*(tabla|tabela|cuadro)\s+\d+",line):
                    r["locators"].append({"page":i,"label":line.strip()[:140]})
        r["locators"]=r["locators"][:80]
    except Exception as e:r["error"]=type(e).__name__+": "+str(e)[:300]
    return r
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:r=list(ex.map(run,json.loads((ROOT/"sources.json").read_text())))
(out/"receipt.json").write_text(json.dumps(r,ensure_ascii=False,indent=2))
for a in r:print("TABLE_AUDIT "+json.dumps(a,ensure_ascii=False),flush=True)

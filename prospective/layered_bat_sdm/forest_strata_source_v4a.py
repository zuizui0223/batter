"""V4A original multi-forest bat paired-stratum source admission (no fitting)."""
import collections, hashlib, io, json, pathlib, re
from urllib.parse import quote, urljoin, urlparse
import requests, openpyxl
OUT=pathlib.Path("layered_v4a");OUT.mkdir(exist_ok=True)
DOI="10.5061/dryad.m0cfxpp66"
EXPECTED=["README.txt","Bat_Activity_Analysis.Rmd","edge_space_foragers.xlsx","narrow_space_foragers.xlsx","open_space_foragers.xlsx"]
REPORT={"status":"START","protocol":"46a3876a089c2753cc71581a692dcc4e31d9a9ac","doi":DOI,"article_doi":"10.1111/1365-2664.14249","files":[],"scope":"source admission only; no ecological fit or inference"}
S=requests.Session();S.headers.update({"User-Agent":"batter-source-audit/1.0","Accept-Encoding":"identity"})
def save():
    (OUT/"report.json").write_text(json.dumps(REPORT,indent=2,allow_nan=False)+"\n")
def ck(x,msg):
    if not x:raise ValueError(msg)
def get_json(u):
    ck(urlparse(u).scheme=="https","non HTTPS metadata link")
    r=S.get(u,timeout=(20,45));r.raise_for_status();return r.json()
def acquire(u,limit):
    ck(urlparse(u).scheme=="https","non HTTPS download link")
    with S.get(u,stream=True,timeout=(20,60)) as r:
        r.raise_for_status()
        ck(not r.headers.get("Content-Type","").lower().startswith("text/html"),"unexpected HTML")
        chunks=[];n=0
        for x in r.iter_content(65536):
            n+=len(x);ck(n<=limit,"byte budget");chunks.append(x)
        return b"".join(chunks)
def digest(raw,d,algo):
    ck(isinstance(d,str) and bool(d),"missing published digest")
    if ":" in d:algo,d=d.split(":",1)
    algo=str(algo or "").lower().replace("-","")
    ck(algo in ("md5","sha1","sha256","sha512"),"unsupported checksum")
    ck(hashlib.new(algo,raw).hexdigest().lower()==d.lower(),"published checksum mismatch")
def nonempty(v):
    return v is not None and str(v).strip().lower() not in ("","na","nan","null")
def inspect_xlsx(raw):
    ck(raw[:2]==b"PK","not OOXML")
    w=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    out=[]
    for sh in w:
        r=list(sh.values);ck(len(r)<=100000 and (sh.max_column or 0)<=300,"workbook dimensions")
        first=next((i for i,x in enumerate(r) if any(nonempty(v) for v in x)),None)
        if first is None:
            out.append({"sheet":sh.title,"empty":True});continue
        head=[str(v) if nonempty(v) else "" for v in r[first]]
        data=[x for x in r[first+1:] if any(nonempty(v) for v in x)]
        cols=[]
        for j,c in enumerate(head):
            values=[x[j] for x in data if j<len(x) and nonempty(x[j])]
            counts=collections.Counter(str(v) for v in values)
            entry={"column":c,"nonmissing":len(values),"missing":len(data)-len(values),"distinct":len(counts)}
            # Only report small categorical level sets explicitly describing observation design.
            if re.search(r"strat|layer|canopy|habitat|guild|period|season|height|vegetation|type",c,re.I) and len(counts)<=12:
                if all(len(k)<=45 and re.fullmatch(r"[A-Za-z0-9 ._+/-]+",k) for k in counts):
                    entry["levels"]=dict(sorted(counts.items()))
            cols.append(entry)
        out.append({"sheet":sh.title,"row_count":len(r),"max_column":sh.max_column,"header_row_1based":first+1,"nonempty_data_rows":len(data),"columns":cols})
    w.close();return out
def main():
    api="https://datadryad.org/api/v2/datasets/"+quote("doi:"+DOI,safe="")
    d=get_json(api);REPORT["metadata"]={"title":d.get("title"),"identifier":d.get("identifier"),"license":d.get("license")}
    ck(DOI.lower() in str(d.get("identifier","")).lower(),"DOI mismatch")
    v=urljoin(api,d["_links"]["stash:version"]["href"]);m=get_json(v)
    lic=m.get("license") or d.get("license") or "";REPORT["metadata"].update({"version_url":v,"version":m.get("versionNumber",m.get("id")),"license":lic})
    page=get_json(urljoin(v,m["_links"]["stash:files"]["href"]))
    fs=page.get("_embedded",{}).get("stash:files",[])
    REPORT["inventory"]=[{k:x.get(k) for k in ("path","size","digest","digestType")} for x in fs]
    lookup={pathlib.PurePosixPath(x["path"]).name:x for x in fs}
    ck(all(k in lookup for k in EXPECTED),"expected source files absent")
    ck(sum(int(lookup[k]["size"]) for k in EXPECTED)<5000000,"total byte budget")
    REPORT["status"]="METADATA_READY";save()
    permitted=any(x in str(lic).lower() for x in ("cc0","cc-by","cc by","creativecommons.org/publicdomain","creativecommons.org/licenses/by/")) and not any(x in str(lic).lower() for x in ("-nc","-nd","noncommercial","noderivatives"))
    for name in EXPECTED:
        f=lookup[name];n=int(f["size"]);url=urljoin(v,f["_links"]["stash:download"]["href"])
        REPORT["attempted_file"]=name;save()
        raw=acquire(url,n);ck(len(raw)==n,"published byte size mismatch")
        digest(raw,f.get("digest"),f.get("digestType"))
        e={"name":name,"size":n,"sha256":hashlib.sha256(raw).hexdigest(),"published_digest_verified":True}
        if name.endswith(".xlsx"):e["workbook"]=inspect_xlsx(raw)
        else:
            text=raw.decode("utf-8-sig",errors="strict")
            e["text_lines"]=len(text.splitlines())
            # Documentation may contain source column semantics; no raw observation rows.
            if name=="README.txt":e["documentation"]=text[:12000]
            else:e["code_design_lines"]=[x[:300] for x in text.splitlines() if re.search(r"read_excel|read\.xlsx|read\.csv|strat|canopy|heterog|height|glmmTMB|sampling|period",x,re.I)][:100]
        if permitted:
            folder=OUT/"verified_public_inputs";folder.mkdir(exist_ok=True);(folder/name).write_bytes(raw);e["archived_public_bytes"]=True
        else:e["archived_public_bytes"]=False
        REPORT["files"].append(e);save()
    REPORT["status"]="SCHEMA_READY_REQUIRES_PAIR_AND_EFFORT_REVIEW"
try:main()
except requests.HTTPError as e:
    code=e.response.status_code if e.response is not None else None
    REPORT.update(status="PUBLIC_ACCESS_STOP" if code in (401,403,429) else "HTTP_STOP",http_status=code)
except Exception as e:
    REPORT.update(status="SOURCE_OR_SCHEMA_STOP",error_type=type(e).__name__,error=str(e)[:180] if not isinstance(e,requests.RequestException) else "transport failure")
save()
print("V4A_STATUS="+REPORT["status"]+" files="+str(len(REPORT["files"])))

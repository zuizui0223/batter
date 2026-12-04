"""Bounded, ordinary public Dryad source intake; no ecological scoring."""
import urllib.request,urllib.error,urllib.parse,json,pathlib,hashlib,zipfile,io,re,csv,os
from collections import Counter
out=pathlib.Path("independent_height_source");out.mkdir(exist_ok=True)
base="https://datadryad.org";doi="10.5061/dryad.mgqnk993n"
o={"status":"START","doi":doi,"requests":{},"members":[],"limits":["no raw GPS or animal identity exported","source schema only","no ecological or detection fit"]}
def save():
    (out/"receipt.json").write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("HEIGHT_SOURCE_RECEIPT",json.dumps(o,allow_nan=False),flush=True)
def get(k,url,cap=5*1024**2):
    rec={"url":url.split("?")[0]};o["requests"][k]=rec
    try:
        with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"Academic public data verification","Accept":"*/*"}),timeout=45) as r:
            rec.update(http=r.status,final_url=r.geturl().split("?")[0],content_type=r.headers.get("Content-Type"))
            n=r.headers.get("Content-Length")
            if n and int(n)>cap:raise ValueError("declared size exceeds budget")
            b=r.read(cap+1)
            if len(b)>cap:raise ValueError("stream exceeds budget")
            rec.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),zip=zipfile.is_zipfile(io.BytesIO(b)))
            return b
    except Exception as e:
        rec["error"]=type(e).__name__+": "+str(e)[:200]
        if isinstance(e,urllib.error.HTTPError):rec["http"]=e.code
        return b""
def obj(b):
    try:return json.loads(b)
    except Exception:return {}
def href(d,k):
    u=d.get("_links",{}).get(k,{}).get("href","")
    return urllib.parse.urljoin(base,u) if u else ""
def chosen(v):
    return {k:v.get(k) for k in ("id","versionNumber","publicationDate","lastModificationDate","storageSize")}
def manifestrow(f):
    return {k:f.get(k) for k in ("path","size","digest","digestType","mimeType","id")}
def inspect(b,name,expected=None):
    s={"name":name,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"md5":hashlib.md5(b).hexdigest()}
    if expected:
        size=expected.get("size");dig=expected.get("digest");kind=str(expected.get("digestType","")).lower().replace("-","")
        if size is not None:assert int(size)==len(b),"manifest size"
        if kind in ("sha256","md5") and dig:
            assert hashlib.new(kind,b).hexdigest().lower()==str(dig).lower(),"manifest digest"
            s["digest_verified"]=kind
    ext=pathlib.PurePosixPath(name).suffix.lower()
    if ext in (".csv",".tsv",".txt",".md") and len(b)<=20*1024**2:
        for enc in ("utf-8-sig","cp932","latin1"):
            try:t=b.decode(enc);break
            except UnicodeDecodeError:continue
        if ext in (".csv",".tsv"):
            rr=csv.reader(io.StringIO(t),delimiter="\t" if ext==".tsv" else ",")
            h=next(rr,[]);n=0;bad=0
            for row in rr:n+=1;bad+=len(row)!=len(h)
            s.update(columns=h[:150],rows=n,ragged=bad)
            # Header only, no coordinate or animal identifiers.
            s["candidate_fields"]=[x for x in h if re.search(r"alt|height|lat|lon|gps|time|date|buzz|individual|animal|track|tag|ground|canopy|accura",x,re.I)]
        elif re.search(r"readme|dictionary|metadata",name,re.I):
            # Record only inventory of relevant terms, not arbitrary raw text or identities.
            s["documentation_terms"]={k:bool(re.search(k,t,re.I)) for k in ("altitude","height","ellipsoid","sea level","ground","latitude","longitude","buzz","accuracy","calibration","vegetation","canopy","LiDAR")}
            s["text_lines"]=len(t.splitlines())
    elif ext==".xlsx":
        import openpyxl
        w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        s["sheets"]=[]
        for sh in w:
            row=next(sh.iter_rows(min_row=1,max_row=1,values_only=True),[])
            s["sheets"].append({"name":sh.title,"nrows":sh.max_row,"ncols":sh.max_column,"columns":[str(x)[:128] for x in row[:150] if x is not None]})
        w.close()
    elif ext==".mat":
        from scipy.io import whosmat
        try:s["mat_variables"]=[{"name":k,"shape":list(v),"kind":c} for k,v,c in whosmat(io.BytesIO(b))]
        except Exception as e:s["mat_schema_stop"]=type(e).__name__
    elif zipfile.is_zipfile(io.BytesIO(b)):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            s["nested_members"]=[{"name":x.filename,"bytes":x.file_size} for x in z.infolist()[:200]]
    o["members"].append(s)
def main():
    meta=obj(get("metadata",base+"/api/v2/datasets/doi%3A"+urllib.parse.quote(doi,safe="")))
    if not meta:o["status"]="METADATA_ACCESS_STOP";return
    vs=obj(get("versions",href(meta,"stash:versions"))) if href(meta,"stash:versions").startswith(base+"/api/") else {}
    lst=vs.get("_embedded",{}).get("stash:versions",[])
    if not lst and href(meta,"stash:version").startswith(base+"/api/"):lst=[obj(get("version",href(meta,"stash:version")))]
    lst=[v for v in lst if v.get("versionNumber") is not None and v.get("publicationDate")]
    o["versions"]=[chosen(v) for v in lst]
    if not lst:o["status"]="VERSION_SUPPORT_STOP";return
    v=max(lst,key=lambda v:int(v["versionNumber"]));vid=v.get("id")
    if not vid:
        m=re.search(r"/versions/(\d+)",href(v,"self"));vid=int(m.group(1)) if m else None
    if not vid:o["status"]="VERSION_ID_STOP";return
    o["chosen_version"]={**chosen(v),"id":vid}
    url=href(v,"stash:files") or base+"/api/v2/versions/"+str(vid)+"/files"
    if not url.startswith(base+"/api/"):raise ValueError("unexpected manifest URL")
    fm=obj(get("files",url));lst=fm.get("_embedded",{}).get("stash:files",[])
    o["manifest"]=[manifestrow(x) for x in lst]
    if not lst:o["status"]="MANIFEST_ACCESS_STOP";return
    if fm.get("total") is not None:assert int(fm["total"])==len(lst),"paginated manifest: stop"
    total=sum(int(x["size"]) for x in lst)
    o["manifest_total_bytes"]=total
    fdict={x["path"]:x for x in lst}
    assert len(fdict)==len(lst)
    if total<=80*1024**2:
        dl=href(v,"stash:download") or base+"/api/v2/versions/"+str(vid)+"/download"
        if not dl.startswith(base+"/api/"):raise ValueError("unexpected archive URL")
        b=get("archive",dl,100*1024**2)
        if zipfile.is_zipfile(io.BytesIO(b)):
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                zs=[x for x in z.infolist() if not x.is_dir()]
                assert sum(x.file_size for x in zs)<=300*1024**2
                assert z.testzip() is None
                o["archive_crc"]="PASS"
                for x in zs:
                    name=x.filename
                    # Exact manifest path, or a unique basename match if archive adds a directory.
                    exp=fdict.get(name)
                    if exp is None:
                        ms=[f for k,f in fdict.items() if pathlib.PurePosixPath(k).name==pathlib.PurePosixPath(name).name]
                        exp=ms[0] if len(ms)==1 else None
                    if x.file_size<=20*1024**2:
                        inspect(z.read(x),name,exp)
                    else:o["members"].append({"name":name,"bytes":x.file_size,"status":"SCHEMA_BUDGET_STOP"})
            o["status"]="ARCHIVE_ACQUIRED_SCHEMA_INSPECTED";return
        # If official archive denied, do not try alternate unofficial endpoints.
        o["status"]="ARCHIVE_ACCESS_STOP";return
    selected=[x for x in lst if int(x["size"])<=20*1024**2 and re.search(r"gps|track|position|height|altitude|buzz|readme|metadata|behavior|behaviour",x["path"],re.I) and pathlib.PurePosixPath(x["path"]).suffix.lower() in (".csv",".tsv",".txt",".md",".xlsx",".mat",".zip")]
    o["selected_small_files"]=[manifestrow(x) for x in selected]
    if not selected or sum(int(x["size"]) for x in selected)>60*1024**2:
        o["status"]="FILE_BUDGET_OR_SCHEMA_STOP";return
    for i,x in enumerate(selected):
        u=href(x,"stash:download")
        if not u.startswith(base+"/api/"):continue
        b=get("member_"+str(i),u,20*1024**2)
        if not b:
            o["status"]="INDIVIDUAL_ACCESS_STOP";return
        inspect(b,x["path"],x)
    o["status"]="SELECTED_SCHEMA_INSPECTED" if o["members"] else "NO_SELECTED_DATA"
try:main()
except Exception as e:o["status"]="STOP";o["error"]=type(e).__name__+": "+str(e)[:240]
finally:save()

"""G33 public folder admission; no outcome scoring."""
from pathlib import Path
import requests,hashlib,json,io,zipfile,re
import pandas as pd,openpyxl
out=Path("output");out.mkdir(exist_ok=True)
rec={"attempts":[],"datasets":{},"files":[]}
S=requests.Session()
S.headers["User-Agent"]="Research data reproducibility audit (public files)"
def get(url,cap=8_500_000,params=None):
    try:
        with S.get(url,params=params,timeout=(8,25),stream=True) as r:
            q={"url":r.url,"status":r.status_code};rec["attempts"].append(q)
            if r.status_code!=200:return None
            b=bytearray()
            for c in r.iter_content(65536):
                b.extend(c)
                if len(b)>cap:q["stop"]="size cap";return None
            q["bytes"]=len(b);return bytes(b)
    except requests.RequestException as e:
        rec["attempts"].append({"url":url,"error":str(e)[:150]});return None
def js(url,params=None):
    b=get(url,1_000_000,params)
    if b is None:return None
    try:return json.loads(b)
    except Exception:rec["attempts"][-1]["stop"]="not JSON";return None
def unpack(x):
    if isinstance(x,list):return x
    if isinstance(x,dict):
        for k in ["data","files","folders","results"]:
            if isinstance(x.get(k),list):return x[k]
    return []
def schema(n,b):
    if n.lower().endswith((".xlsx",".xlsm")):
        w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        return {"sheets":[{"name":s.title,"rows":s.max_row,"cols":s.max_column,"header":[str(x)[:100] if x is not None else None for x in next(s.values)]} for s in w]}
    if n.lower().endswith((".csv",".tsv")):
        d=pd.read_csv(io.BytesIO(b),sep=None,engine="python",encoding_errors="replace")
        return {"rows":len(d),"columns":d.columns.tolist(),"nonmissing":d.notna().sum().to_dict(),"distinct":d.nunique().to_dict()}
    if n.lower().endswith(".zip"):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            assert z.testzip() is None
            return {"members":[{"name":i.filename,"bytes":i.file_size} for i in z.infolist()][:150]}
    if n.lower().endswith((".m",".r",".py",".txt",".md")):
        lines=b.decode("utf8",errors="replace").splitlines()
        return {"lines":len(lines),"relevant_lines":[x[:300] for x in lines if re.search(r'(?i)success|capture|glean|hawk|habitat|duration|altitude|readtable|read.csv|read_excel|forag|bout|attack',x)][:70]}
    if n.lower().endswith(".mat"):
        from scipy.io import whosmat
        return {"variables":whosmat(io.BytesIO(b))}
    return {}
for id,version in [("smx7n93syw",1),("9gnxdgxm95",4)]:
    key=id+"."+str(version);base="https://data.mendeley.com/public-api/datasets/"+id
    f=js(base+"/folders",{"version":version})
    root=js(base+"/files",{"folder_id":"root","version":version})
    # Website public folder endpoint has parent_id; root listing is not folder enumeration.
    ff=unpack(f)
    if not ff:
        f2=js(base+"/folders",{"parent_id":"root","version":version})
        ff=unpack(f2)
    manifest=[(None,"root",x) for x in unpack(root)]
    seen=set();todo=[(x,"") for x in ff if isinstance(x,dict)]
    folder_info=[]
    while todo and len(seen)<35:
        x,prefix=todo.pop(0);fid=x.get("id");name=x.get("name",x.get("filename",""))
        if not fid or fid in seen:continue
        seen.add(fid);path=prefix+"/"+name
        folder_info.append({"id":fid,"name":name,"path":path,"parent":x.get("parent_id")})
        # Only public folder listings. Skip audio/diet code if not relevant.
        if re.search(r'(?i)audio|wav|birdcalldata|diet|feces|genetic|dna',path):continue
        y=js(base+"/files",{"folder_id":fid,"version":version})
        manifest.extend((fid,path,z) for z in unpack(y))
        ch=js(base+"/folders",{"parent_id":fid,"version":version})
        todo.extend((z,path) for z in unpack(ch) if isinstance(z,dict))
    ds={"folder_response_type":type(f).__name__,"folders":folder_info,"manifest":[]};rec["datasets"][key]=ds
    downloaded=0;used=set()
    for fid,path,x in manifest:
        if not isinstance(x,dict):continue
        n=x.get("filename",x.get("name",""));c=x.get("content_details",{}) or {};size=x.get("size",c.get("size",0));h=c.get("sha256_hash")
        u=c.get("download_url",x.get("download_url"));fileid=x.get("id")
        if not fileid or fileid in used:continue
        used.add(fileid);ds["manifest"].append({"name":n,"path":path,"size":size,"sha256":h,"id":fileid})
        if not u or not isinstance(size,(int,float)) or size<=0 or size>8_000_000 or downloaded+size>30_000_000:continue
        if not n.lower().endswith((".xlsx",".xlsm",".csv",".tsv",".mat",".zip",".txt",".md",".m",".r",".py")):continue
        if re.search(r'(?i)diet|feces|genetic|dna|passerine|wings_repository|wav',path+"/"+n):continue
        raw=get(u)
        if raw is None:continue
        sha=hashlib.sha256(raw).hexdigest()
        v={"dataset":key,"path":path,"name":n,"size":len(raw),"sha256":sha,"expected":h,"catalogue_size":size};rec["files"].append(v)
        if len(raw)!=size or (h and h!=sha):v["stop"]="checksum or size mismatch";continue
        if raw.lstrip().lower().startswith((b"<html",b"<!doctype")):v["stop"]="HTML";continue
        p=out/key/fileid/Path(n).name;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(raw);downloaded+=len(raw)
        try:v.update(schema(n,raw))
        except Exception as e:v["parse_error"]=str(e)[:200]
# Only metadata: published article supplement listings via Crossref and Europe PMC.
a=js("https://www.ebi.ac.uk/europepmc/webservices/rest/search",{"query":"DOI:10.1242/jeb.243402","format":"json","resultType":"core"})
if isinstance(a,dict):rec["mizuguchi"]=[{k:x.get(k) for k in ["id","pmcid","doi","hasSuppl","dataLinksTags","isOpenAccess"]} for x in a.get("resultList",{}).get("result",[])]
(out/"receipt.json").write_text(json.dumps(rec,indent=2,default=str)+"\n")
for k,v in rec["datasets"].items():print("G33_MANIFEST="+json.dumps({"dataset":k,**v},separators=(",",":"),default=str),flush=True)
for v in rec["files"]:print("G33_FILE="+json.dumps(v,separators=(",",":"),default=str),flush=True)
print("G33_ATTEMPTS="+json.dumps({"attempts":rec["attempts"],"mizuguchi":rec.get("mizuguchi")},separators=(",",":"),default=str),flush=True)

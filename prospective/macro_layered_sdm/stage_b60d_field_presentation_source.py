"""B60D direct field fruit presentation source acquisition, no ecological score."""
from pathlib import Path
import hashlib,io,json,re,sys,zipfile
from urllib.parse import urljoin
import requests,pandas as pd
from openpyxl import load_workbook
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def req(x,m):
    if not bool(x):raise ValueError(m)
def member(f,pin,n):
    b=(ROOT/f).read_bytes();req(sha(b)==pin,f+" hash")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        req(z.testzip() is None,"CRC");a=[x for x in z.namelist() if x.endswith(n)];req(len(a)==1,n);return z.read(a[0])
nw=pd.read_csv(io.BytesIO(member("b58f.zip","467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e","resource_source_ledger.csv")),dtype=str,keep_default_na=False)
ow=pd.read_csv(io.BytesIO(member("b59b.zip","dd9fc2cdfc14991409e7feced1b74a3aa267da30cbc3c267c1532cc04a86be90","fruit_resource_ledger.csv")),dtype=str,keep_default_na=False)
nw=nw[nw.Interaction.eq("Frugivory")]
def norm(s):return " ".join(str(s).strip().casefold().replace("_"," ").split())
def binomial(s):return bool(re.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+",norm(s))) and norm(s).split()[1] not in ["sp","spp","indet","unknown","species","cf","aff"]
def overlaps(taxa):
    out={}
    for tag,d in [("new_world",nw),("old_world",ow)]:
        m=d.plant.map(norm).isin(taxa)|d.accepted_name.map(norm).isin(taxa)
        a=d[m];out[tag]={"plants":sorted(set(a.plant.map(norm))&taxa|set(a.accepted_name.map(norm))&taxa),"bats":int(a.bat.nunique()),"pairs":len(a[["bat","plant"]].drop_duplicates()),"rows":len(a)}
    return out
s=requests.Session();s.headers["User-Agent"]="EcologicalSourceAudit/1.0"
events=[];files=[];tables=[]
def get(u,limit=100_000_000):
    try:
        with s.get(u,timeout=45,stream=True) as r:
            e={"url":u,"http":r.status_code,"type":r.headers.get("Content-Type")};events.append(e)
            if not r.ok:return None
            b=bytearray()
            for part in r.iter_content(131072):
                b.extend(part)
                if len(b)>limit:e["stop"]="size bound";return None
            e["bytes"]=len(b);return bytes(b)
    except requests.RequestException as e:events.append({"url":u,"error":str(e)});return None
def save(b,name):
    fn=sha(b)[:12]+"_"+re.sub(r"[^A-Za-z0-9._-]+","_",Path(name).name)[:120]
    (OUT/fn).write_bytes(b);return fn
def audit(b,name,origin,depth=0):
    fn=save(b,name);f={"name":name,"stored":fn,"origin":origin,"bytes":len(b),"sha256":sha(b)};files.append(f)
    def table(d,label):
        # Species names may be split into genus/epithet; audit literal full names only now.
        taxa={norm(x) for col in d for x in d[col] if binomial(x)}
        keys=[c for c in d if re.search(r"species|taxon|scientific|genus|epithet|presentation|caulif|ramif|fruit.*(position|place)|plant.*id|db(h|h_cm)|elev|site|transect",str(c),re.I)]
        cats={}
        for c in keys:
            v=d[c].astype(str).value_counts()
            if len(v)<=30:cats[str(c)]={str(x):int(y) for x,y in v.items()}
        t={"file":name,"label":label,"rows":len(d),"columns":list(map(str,d.columns)),"preview":d.head(4).astype(str).to_dict("records"),"candidate_fields":list(map(str,keys)),"literal_values":cats,"overlap":overlaps(taxa)}
        tables.append(t)
    try:
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            req(z.testzip() is None,"CRC");f["members"]=z.namelist()[:150]
            if "xl/workbook.xml" in z.namelist():
                w=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
                for sh in w:
                    rows=list(sh.values)
                    if not rows:continue
                    headers=[str(x) if x is not None else f"unnamed_{j}" for j,x in enumerate(rows[0])]
                    if len(set(headers))!=len(headers):headers=[f"{j}:{v}" for j,v in enumerate(headers)]
                    table(pd.DataFrame(rows[1:],columns=headers).fillna("").astype(str),sh.title)
                w.close()
            elif depth<2:
                for m in z.infolist():
                    if not m.is_dir() and m.file_size<=40_000_000 and m.filename.lower().endswith((".xlsx",".csv",".tsv",".txt",".r",".rmd",".md",".pdf",".docx")):
                        audit(z.read(m),m.filename,origin+" archive member",depth+1)
    except zipfile.BadZipFile:
        if name.lower().endswith((".csv",".tsv")):
            try:table(pd.read_csv(io.BytesIO(b),sep="\t" if name.lower().endswith(".tsv") else ",",dtype=str,keep_default_na=False),"csv")
            except Exception as e:f["error"]=str(e)
    except Exception as e:f["audit_error"]=str(e)
meta=get("https://api.figshare.com/v2/articles/30043075/versions/1",5_000_000)
out={"stage":"B60D","effect_scoring":False,"status":"SOURCE_STOP","requests":events,"files":files,"tables":tables}
if meta:
    save(meta,"figshare_metadata.json");d=json.loads(meta)
    out["metadata"]={k:d.get(k) for k in ["id","title","doi","version","resource_doi","license","description"]}
    out["catalogue"]=[{k:f.get(k) for k in ["id","name","size","computed_md5","supplied_md5","downloadUrl","download_url"]} for f in d.get("files",[])]
    req(d.get("id")==30043075 and d.get("version")==1 and "30043075" in str(d.get("doi","")),"article version")
    for f in d.get("files",[]):
        n=f.get("name","");u=f.get("downloadUrl") or f.get("download_url")
        if not u or f.get("size",0)>100_000_000:continue
        b=get(u)
        if b is None:continue
        md5=f.get("computed_md5") or f.get("supplied_md5")
        if len(b)!=f.get("size") or not md5 or hashlib.md5(b).hexdigest()!=md5:
            events.append({"file":n,"stop":"size or MD5 mismatch"});continue
        audit(b,n,"Figshare version1 exact MD5")
    if tables:out["status"]="ORIGINAL_TABLES_RECOVERED_SCHEMA_REVIEW_REQUIRED"
    elif files:out["status"]="FILES_RECOVERED_NO_STRUCTURED_TABLE"
(OUT/"result.json").write_text(json.dumps(out,ensure_ascii=False,indent=2,default=str))
brief={k:v for k,v in out.items() if k!="tables"}
brief["tables"]=[{k:v for k,v in t.items() if k!="preview"}|{"preview":t.get("preview",[])[:2]} for t in tables]
print("B60D_RESULT",json.dumps(brief,ensure_ascii=False,default=str),flush=True)

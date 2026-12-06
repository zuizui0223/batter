"""B60A original fruit-presentation source intake and literal plant-name overlap, no effects."""
from pathlib import Path
import hashlib,io,json,re,sys,zipfile
from urllib.parse import quote,urljoin
import requests
from bs4 import BeautifulSoup
from openpyxl import load_workbook
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def require(x,m):
    if not bool(x):raise ValueError(m)
def member(f,pin,n):
    b=(ROOT/f).read_bytes();require(sha(b)==pin,f+" hash")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        require(z.testzip() is None,f+" CRC")
        a=[x for x in z.namelist() if x.endswith(n)];require(len(a)==1,n+" unique");return z.read(a[0])
nw=pd.read_csv(io.BytesIO(member("b58f.zip","467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e","resource_source_ledger.csv")),dtype=str,keep_default_na=False)
ow=pd.read_csv(io.BytesIO(member("b59b.zip","dd9fc2cdfc14991409e7feced1b74a3aa267da30cbc3c267c1532cc04a86be90","fruit_resource_ledger.csv")),dtype=str,keep_default_na=False)
nw=nw[nw.Interaction.eq("Frugivory")].copy()
def norm(s):return " ".join(str(s).strip().casefold().replace("_"," ").split())
def binomial(s):
    s=norm(s);return bool(re.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+",s)) and s.split()[1] not in ["sp","spp","indet","unknown","species","cf","aff"]
def names(d):
    return set(norm(x) for c in ["plant","accepted_name"] if c in d for x in d[c] if binomial(x))
food={"new_world":names(nw),"old_world":names(ow)}
def overlap(cand):
    ans={}
    for tag,d in [("new_world",nw),("old_world",ow)]:
        keep=d.plant.map(norm).isin(cand)
        if "accepted_name" in d:keep|=d.accepted_name.map(norm).isin(cand)
        a=d[keep]
        ans[tag]={"literal_plant_matches":sorted(cand&food[tag]),"bats":int(a.bat.nunique()),"pairs":int(len(a[["bat","plant"]].drop_duplicates())),"rows":len(a)}
    return ans
def audit_job(spec):
    tag,typ,id=spec
    dest=OUT/tag;dest.mkdir(exist_ok=True)
    report={"source":tag,"id":id,"requests":[],"files":[],"tables":[]}
    s=requests.Session();s.headers["User-Agent"]="Mozilla/5.0 (compatible; ecological-source-audit/1.0)"
    def get(u,max_bytes=40_000_000):
        try:
            with s.get(u,timeout=30,stream=True) as r:
                ev={"url":u,"http":r.status_code,"type":r.headers.get("Content-Type","")};report["requests"].append(ev)
                if not r.ok:return None
                b=bytearray()
                for part in r.iter_content(131072):
                    b.extend(part)
                    if len(b)>max_bytes:ev["stop"]="size bound";return None
                ev["bytes"]=len(b);return bytes(b)
        except requests.RequestException as e:report["requests"].append({"url":u,"error":str(e)});return None
    def save(b,name):
        p=dest/(sha(b)[:12]+"_"+re.sub(r"[^A-Za-z0-9._-]+","_",name.split("/")[-1])[:120])
        p.write_bytes(b);return p
    def audit(b,name,origin,depth=0):
        h=sha(b)
        if any(f["sha256"]==h for f in report["files"]):return
        p=save(b,name);f={"filename":name,"stored":p.name,"bytes":len(b),"sha256":h,"origin":origin};report["files"].append(f)
        try:
            z=zipfile.ZipFile(io.BytesIO(b))
            if z.testzip() is not None:raise ValueError("CRC")
            f["members"]=z.namelist()[:100]
            if "xl/workbook.xml" in z.namelist():
                w=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
                for sh in w:
                    # Keep exact literal cell structure and assess all exact binomial cells;
                    # not a trait merge until source semantics inspected.
                    preview=[];taxa=set()
                    for i,row in enumerate(sh.iter_rows(values_only=True)):
                        if i<12:preview.append([str(x)[:160] if x is not None else None for x in row[:40]])
                        for v in row:
                            if isinstance(v,str) and binomial(v):taxa.add(norm(v))
                    tt={"file":name,"sheet":sh.title,"rows":sh.max_row,"cols":sh.max_column,"preview":preview,"overlap":overlap(taxa)}
                    report["tables"].append(tt)
                w.close()
            elif depth<1:
                for m in z.infolist():
                    if m.is_dir() or m.file_size>30_000_000:continue
                    if m.filename.lower().endswith((".xlsx",".xlsm",".csv",".tsv",".txt",".xml",".pdf",".doc",".docx",".md")):
                        audit(z.read(m),m.filename,origin+" member",depth+1)
        except zipfile.BadZipFile:
            if name.lower().endswith((".csv",".tsv")):
                try:
                    d=pd.read_csv(io.BytesIO(b),sep="\t" if name.endswith(".tsv") else ",",dtype=str,keep_default_na=False)
                    taxa={norm(x) for c in d for x in d[c] if binomial(x)}
                    report["tables"].append({"file":name,"rows":len(d),"cols":list(d.columns),"preview":d.head(5).to_dict("records"),"overlap":overlap(taxa)})
                except Exception as e:f["table_error"]=str(e)
            # No PDF/image digitization or automatic trait interpretation.
        except Exception as e:f["audit_error"]=str(e)
    if typ=="dryad":
        api="https://datadryad.org/api/v2/datasets/"+quote("doi:"+id,safe="")
        raw=get(api)
        if raw:
            save(raw,"dataset.json");m=json.loads(raw);report["dataset_title"]=m.get("title")
            v=m.get("_links",{}).get("stash:version",{}).get("href")
            if not v:
                vlink=m.get("_links",{}).get("stash:versions",{}).get("href")
                if vlink:
                    vr=get(urljoin(api,vlink))
                    if vr:
                        save(vr,"versions.json");vl=json.loads(vr).get("_embedded",{}).get("stash:versions",[])
                        if vl:v=vl[0].get("_links",{}).get("self",{}).get("href")
            if v:
                vu=urljoin(api,v);vb=get(vu)
                if vb:
                    save(vb,"version.json");vv=json.loads(vb);fl=vv.get("_links",{}).get("stash:files",{}).get("href")
                    if fl:
                        fb=get(urljoin(vu,fl))
                        if fb:
                            save(fb,"files.json");ff=json.loads(fb).get("_embedded",{}).get("stash:files",[])
                            report["catalogue"]=[{"path":f.get("path"),"size":f.get("size"),"links":f.get("_links")} for f in ff]
                            for f in ff:
                                n=f.get("path","")
                                if not n.lower().endswith((".xlsx",".xls",".csv",".tsv",".md")):continue
                                dl=f.get("_links",{}).get("stash:download",{}).get("href")
                                if dl:
                                    b=get(urljoin(api,dl))
                                    if b:audit(b,n,"Dryad official file")
        # Only publicly linked landing-page downloads, no guessing or auth bypass.
        page=get("https://datadryad.org/dataset/doi:"+id)
        if page:
            save(page,"landing.html")
            soup=BeautifulSoup(page,"html.parser")
            links=[]
            for a in soup.find_all("a",href=True):
                txt=a.get_text(" ",strip=True);href=a["href"]
                if re.search(r"\.(xlsx|xls|csv|tsv)(?:$|\s)",txt,re.I) and re.search(r"download|file_stream",href,re.I):
                    links.append((txt,urljoin("https://datadryad.org",href)))
            report["public_file_links"]=links
            for n,u in links[:10]:
                if any(f["filename"]==n for f in report["files"]):continue
                b=get(u)
                if b:audit(b,n,"Dryad public landing link")
    else:
        base="https://www.ebi.ac.uk/europepmc/webservices/rest/"+id
        xml=get(base+"/fullTextXML")
        if xml:
            save(xml,"fulltext.xml")
            soup=BeautifulSoup(xml,"xml")
            report["article_doi"]=[x.get_text(strip=True) for x in soup.find_all("article-id",attrs={"pub-id-type":"doi"})]
            report["supplements"]=[{"id":x.get("id"),"label":x.get_text(" ",strip=True)[:400],"hrefs":[g.get("xlink:href") for g in x.find_all(["media","graphic","ext-link"])]} for x in soup.find_all("supplementary-material")]
            for t in soup.find_all("table-wrap"):
                rows=[[c.get_text(" ",strip=True) for c in tr.find_all(["td","th"])] for tr in t.find_all("tr")]
                if not rows:continue
                taxa={norm(x) for row in rows for x in row if binomial(x)}
                r={"file":"JATS","table_id":t.get("id"),"label":t.find("label").get_text(strip=True) if t.find("label") else "", "caption":t.find("caption").get_text(" ",strip=True)[:500] if t.find("caption") else "", "rows":len(rows),"preview":rows[:6],"overlap":overlap(taxa)}
                report["tables"].append(r)
                (dest/("jats_table_"+str(len(report["tables"]))+".json")).write_text(json.dumps(rows,ensure_ascii=False))
        b=get(base+"/supplementaryFiles")
        if b:audit(b,"supplementary.zip","Europe PMC original supplement")
    (dest/"result.json").write_text(json.dumps(report,indent=2,ensure_ascii=False))
    return report
specs=[("piper2026","dryad","10.5061/dryad.c866t1gn4"),("annonaceae2019","dryad","10.5061/dryad.2hd8b0s"),("ficus2010","pmc","PMC2930445"),("piper_observations2024","pmc","PMC11316396")]
with ThreadPoolExecutor(max_workers=4) as ex:reports=list(ex.map(audit_job,specs))
out={"stage":"B60A","effect_scoring":False,"diet_input":{"new_world_rows":len(nw),"old_world_rows":len(ow)},"sources":reports}
(OUT/"result.json").write_text(json.dumps(out,ensure_ascii=False,indent=2))
for r in reports:
    brief={k:v for k,v in r.items() if k!="tables"}
    brief["tables"]=[{k:v for k,v in t.items() if k!="preview"}|{"preview":t.get("preview",[])[:5]} for t in r["tables"]]
    print("B60A_SOURCE",json.dumps(brief,ensure_ascii=False),flush=True)

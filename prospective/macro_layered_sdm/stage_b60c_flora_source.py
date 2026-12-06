"""B60C: bounded flora text source pilot; no fitted ecological effects."""
import hashlib,io,json,re,sys,time,zipfile
from pathlib import Path
from urllib.parse import quote,urljoin,urlparse
from urllib.robotparser import RobotFileParser
import requests,pandas as pd,numpy as np
from bs4 import BeautifulSoup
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
nw=nw[nw.Interaction.eq("Frugivory")&nw.status.eq("matched")].copy()
ow=ow[ow.name_status.eq("matched")].copy()
def norm(v):return " ".join(str(v).strip().casefold().split())
def roster(d,tag):
    d=d.copy();d["name"]=d.accepted_name.map(norm);d=d[d.name.str.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+")&d.accepted_id.ne("")]
    p=d.groupby(["accepted_id","name"]).bat.nunique().reset_index(name="degree").sort_values(["degree","name"],ascending=[False,True])
    req(p.accepted_id.is_unique and p.name.is_unique,"accepted identity")
    p["lineage"]=tag
    return p
rng=np.random.default_rng(20261206);pool=[];pilots=[]
for d,tag in [(nw,"new_world"),(ow,"old_world")]:
    p=roster(d,tag);pool.append(p)
    high=p.head(12).copy();high["arm"]="high_degree"
    tail=p.iloc[12:];rand=tail.iloc[sorted(rng.choice(len(tail),size=min(12,len(tail)),replace=False))].copy();rand["arm"]="random"
    pilots.extend([high,rand])
P=pd.concat(pilots,ignore_index=True);P.to_csv(OUT/"pilot_roster.csv",index=False)
U=pd.concat(pool,ignore_index=True);U.to_csv(OUT/"full_plant_roster.csv",index=False)
names=sorted(set(P.name));s=requests.Session();s.headers["User-Agent"]="EcologicalSourceAudit/1.0 (public academic data source pilot)"
events=[];zout=[]
for id in ["20027402","18863867","21455238"]:
    u="https://zenodo.org/api/records/"+id
    try:
        r=s.get(u,timeout=25);ev={"url":u,"http":r.status_code,"bytes":len(r.content)}
        if r.ok:
            (OUT/("zenodo_"+id+".json")).write_bytes(r.content);d=r.json()
            ev.update(title=d.get("metadata",{}).get("title"),access_right=d.get("metadata",{}).get("access_right"),access=d.get("access"),embargo_date=d.get("metadata",{}).get("embargo_date"),files=[{"key":f.get("key"),"size":f.get("size"),"checksum":f.get("checksum"),"links":f.get("links")} for f in d.get("files",[])])
        zout.append(ev)
    except (requests.RequestException,ValueError) as e:zout.append({"url":u,"error":str(e)})
BASE="https://powo.science.kew.org";limit=100;calls=0;blocked=False;last=0
def get(url,kind):
    global calls,blocked,last
    if blocked or calls>=limit:return None
    time.sleep(max(0,.75-(time.monotonic()-last)));calls+=1
    try:
        r=s.get(url,timeout=18);last=time.monotonic();typ=r.headers.get("Content-Type","")
        events.append({"url":url,"kind":kind,"http":r.status_code,"type":typ,"bytes":len(r.content),"sha256":sha(r.content)})
        if r.status_code in [403,429] or "cf-chl-" in r.text[:10000] or "Just a moment..." in r.text[:2000]:
            blocked=True;return None
        if r.ok:return r
    except requests.RequestException as e:events.append({"url":url,"kind":kind,"error":str(e)})
    return None
# Parse official robots, only request linked HTML when allowed. API robots restrictions also observed.
rr=get(BASE+"/robots.txt","robots");robots=RobotFileParser();robots.set_url(BASE+"/robots.txt")
if rr is not None:robots.parse(rr.text.splitlines());(OUT/"powo_robots.txt").write_text(rr.text)
else:
    # No HTML collection if robots could not be checked; stop POWO if challenged.
    robots=None
def allowed(url):return robots is not None and robots.can_fetch("EcologicalSourceAudit",url)
def fetch(url,kind):
    if not allowed(url):
        events.append({"url":url,"kind":kind,"stop":"robots unavailable/disallows"});return None
    return get(url,kind)
PATTERNS={
 "trunk":r"\b(?:cauliflor(?:ous|y)|(?:on|from|along)\s+(?:the\s+)?(?:main\s+)?trunks?)\b",
 "old_branch":r"\b(?:ramiflor(?:ous|y)|(?:on|from|along)\s+(?:the\s+)?(?:old|older|leafless|woody)\s+branches?)\b",
 "axillary":r"\b(?:axillary|(?:in|from)\s+(?:the\s+)?(?:leaf\s+)?axils?)\b",
 "terminal":r"\b(?:terminal|(?:at|on)\s+(?:the\s+)?(?:branch|shoot)\s+(?:tips?|ends?))\b",
 "ground":r"\b(?:geocarp(?:ic|ous|y)|(?:on|at|below|under)\s+(?:the\s+)?ground(?:\s+level)?)\b",
 "pendant":r"\b(?:pendulous|pendent|pendant|hanging|drooping)\b"
}
FRUIT=re.compile(r"\b(?:fruits?|figs?|syconia|syconium|infructescences?|berries|berry|drupes?)\b",re.I)
FLOWER=re.compile(r"\b(?:flowers?|inflorescences?|floral|blossoms?)\b",re.I)
def fragments(obj,path=""):
    out=[]
    if isinstance(obj,dict):
        for k,v in obj.items():
            p=path+"."+str(k)
            if isinstance(v,str) and len(v)>20 and re.search(r"description|morpholog|character|text|content",p,re.I):out.append((p,v))
            elif isinstance(v,(dict,list)):out.extend(fragments(v,p))
    elif isinstance(obj,list):
        for i,v in enumerate(obj):out.extend(fragments(v,path+"["+str(i)+"]"))
    return out
def json_read(r,fn):
    try:
        obj=r.json();(OUT/fn).write_bytes(r.content);return obj
    except ValueError:return None
records=[];candidates=[]
for i,name in enumerate(names):
    row={"name":name,"taxon_status":"NOT_ATTEMPTED","description_status":"NOT_ATTEMPTED","candidates":0}
    if blocked or calls>=limit:
        records.append(row);continue
    u=BASE+"/api/2/search?q="+quote(name)
    r=fetch(u,"search")
    if r is None:
        row["taxon_status"]="SEARCH_STOP";records.append(row);continue
    a=json_read(r,f"search_{i:03d}.json")
    if not isinstance(a,dict):
        row["taxon_status"]="NON_JSON";records.append(row);continue
    exact=[x for x in a.get("results",[]) if isinstance(x,dict) and norm(x.get("name",""))==name and x.get("fqId")]
    acc=[x for x in exact if x.get("accepted") is True or norm(x.get("taxonomicStatus",""))=="accepted"]
    row["exact_results"]=len(exact);row["accepted_results"]=len(acc)
    if len({x["fqId"] for x in acc})!=1:
        row["taxon_status"]="UNRESOLVED";records.append(row);continue
    fq=acc[0]["fqId"];row.update(taxon_status="EXACT_ACCEPTED",fqid=fq)
    tu=BASE+"/api/2/taxon/"+quote(fq,safe=":")
    tr=fetch(tu,"taxon")
    texts=[];provenance=[]
    if tr is not None:
        d=json_read(tr,f"taxon_{i:03d}.json")
        if isinstance(d,dict):
            row["taxon_keys"]=list(d.keys())
            if norm(d.get("name",""))==name:
                # Only descriptive fields directly under descriptions/morphology; ignore unrelated taxonomic text.
                for k,v in d.items():
                    if re.search(r"description|morphology|characteristics",k,re.I):
                        if isinstance(v,str):texts.append((k,v,tu))
                        else:texts.extend((k+p,t,tu) for p,t in fragments(v,k))
    # Optional linked public HTML is intentionally not scraped automatically: first audit API and robots.
    row["description_status"]="CANDIDATE_TEXT" if texts else "NO_DESCRIPTIVE_FIELD"
    row["description_fields"]=[k for k,_,_ in texts]
    seen=set()
    for path,v,source in texts:
        t=BeautifulSoup(v,"html.parser").get_text(" ",strip=True)
        for sent in re.split(r"(?<=[.;])\s+|\n+",t):
            if not FRUIT.search(sent):continue
            for cat,rx in PATTERNS.items():
                if re.search(rx,sent,re.I):
                    z=(cat,sent)
                    if z in seen:continue
                    seen.add(z)
                    candidates.append({"name":name,"fqid":fq,"field":path,"source":source,"category":cat,"verbatim_candidate":sent[:600],"flower_context":bool(FLOWER.search(sent)),"negation_or_uncertainty":bool(re.search(r"\b(?:not|never|rarely|sometimes|perhaps|possibly|may|or)\b",sent,re.I)),"status":"REVIEW_REQUIRED"})
    row["candidates"]=len(seen);records.append(row)
R=pd.DataFrame(records);R.to_csv(OUT/"pilot_status.csv",index=False);pd.DataFrame(candidates,columns=["name","fqid","field","source","category","verbatim_candidate","flower_context","negation_or_uncertainty","status"]).to_csv(OUT/"lexical_candidates.csv",index=False)
out={"stage":"B60C","effect_scoring":False,"source_pilot_only":True,"food_rosters":U.groupby("lineage").name.nunique().to_dict(),"pilot_by_lineage":P.groupby("lineage").name.nunique().to_dict(),"unique_pilot":len(names),"powo_calls":calls,"powo_blocked":blocked,"taxon_status":R.taxon_status.value_counts().to_dict(),"description_status":R.description_status.value_counts().to_dict(),"candidate_taxa":int((R.candidates>0).sum()),"candidate_rows":len(candidates),"zenodo":zout,"requests":events,"records":records,"candidate_preview":candidates[:25],"status":"MANUAL_SOURCE_REVIEW_REQUIRED" if candidates else "NO_VALIDATED_PLACEMENT_EVIDENCE"}
(OUT/"result.json").write_text(json.dumps(out,ensure_ascii=False,indent=2))
print("B60C_RESULT",json.dumps(out,ensure_ascii=False),flush=True)

#!/usr/bin/env python3
"""Metadata-only systematic discovery; not full-text eligibility or ecological inference."""
import argparse, csv, datetime, hashlib, json, re, time, unicodedata, urllib.parse, urllib.request, urllib.error
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from collections import defaultdict

ROOT=Path(__file__).resolve().parent
CFG=json.loads((ROOT/"queries.json").read_text(encoding="utf8"))
CAP=CFG["page_cap_per_query"]
def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
def doi(s):
    s=(s or "").strip().lower()
    s=re.sub(r"^(https?://(?:dx\.)?doi\.org/|doi:\s*)","",s)
    return s.rstrip(".,;") if re.match(r"^10\.\d{4,9}/\S+$",s) else ""
def norm(s):
    s=unicodedata.normalize("NFKD",s or "").casefold()
    return "".join(c for c in s if c.isalnum())
def yr(x):
    try: return int(str(x)[:4])
    except (ValueError,TypeError): return None
def get(url,params):
    u=url+("?" + urllib.parse.urlencode(params) if params else "")
    for attempt in range(3):
        try:
            req=urllib.request.Request(u,headers={"User-Agent":"BatVerticalDB/0.2 (https://github.com/zuizui0223/batter)","Accept":"application/json"})
            with urllib.request.urlopen(req,timeout=20) as response:
                raw=response.read()
            return json.loads(raw),hashlib.sha256(raw).hexdigest(),u
        except (urllib.error.HTTPError,urllib.error.URLError,TimeoutError,ValueError) as e:
            if attempt==2 or isinstance(e,urllib.error.HTTPError) and e.code not in (429,500,502,503,504): raise
            delay=5*(2**attempt)
            if isinstance(e,urllib.error.HTTPError) and e.code==429:
                try: delay=max(delay,int(e.headers.get("Retry-After","0")))
                except (ValueError,TypeError): pass
                if delay>30: raise
            time.sleep(delay)
def harvest(spec):
    platform=spec["platform"]; params=dict(spec["params"]); url=spec["url"]
    found={}; pages=[]; first_count=None; last_count=None; error=None; done=False; duplicates=0
    start=now()
    try:
        for i in range(1,CAP+1):
            if platform=="OpenAlex": params["page"]=i
            if platform=="DataCite": params["page[number]"]=i
            data,sha,u=get(url,params)
            if platform=="OpenAlex":
                count=int(data["meta"]["count"]); raw=data["results"]
                entries=[(x["id"],x.get("doi"),x.get("title"),x.get("publication_year"),x.get("type"),x.get("language"),x.get("publication_date"),x.get("id")) for x in raw]
            elif platform=="EuropePMC":
                count=int(data["hitCount"]); raw=data.get("resultList",{}).get("result",[])
                entries=[(x["source"]+":"+x["id"],x.get("doi"),x.get("title"),x.get("pubYear"),x.get("pubType"),None,x.get("firstPublicationDate"),"https://europepmc.org/article/"+x["source"]+"/"+x["id"]) for x in raw]
            else:
                count=int(data["meta"]["total"]); raw=data["data"]
                entries=[]
                for x in raw:
                    a=x["attributes"]
                    titles=a.get("titles") or []
                    entries.append((x["id"],a.get("doi") or x["id"],titles[0].get("title") if titles else None,a.get("publicationYear"),(a.get("types") or {}).get("resourceTypeGeneral"),None,None,a.get("url")))
            if first_count is None: first_count=count
            last_count=count
            pages.append({"page":i,"returned":len(raw),"reported_total":count,"sha256":sha,"request":u})
            for k,d,t,y,typ,lang,date,link in entries:
                if k in found: duplicates+=1
                found[k]={"platform":platform,"native_id":k,"doi":doi(d),"title":t or "","year":yr(y),"type":typ or "","language":lang or "","date":date or "","url":link or "","query_id":spec["id"]}
            if len(found)>=count or not raw:
                done=True;break
            if platform=="EuropePMC":
                nxt=data.get("nextCursorMark")
                if not nxt or nxt==params["cursorMark"]: break
                params["cursorMark"]=nxt
            if platform=="DataCite":
                # The API next URL dropped sort=name in the first run. Keep the original
                # query and stable DOI-name order explicitly on every page.
                if not data.get("links",{}).get("next"): break
            if i<CAP: time.sleep(2.0 if platform=="OpenAlex" else .5)
    except Exception as e:
        error=type(e).__name__+": "+str(e)[:300]
    complete=done and error is None and first_count==last_count==len(found) and duplicates==0
    return list(found.values()),{"query_id":spec["id"],"platform":platform,"start_utc":start,"end_utc":now(),"first_reported_total":first_count,"last_reported_total":last_count,"unique_returned":len(found),"duplicate_native_ids":duplicates,"complete":complete,"error":error,"pages":pages}

def merge(records):
    # Exact DOI first; within title-year, attach a DOI-less record only if exactly
    # one DOI exists. Distinct DOIs are never automatically merged.
    native={}
    for r in records:
        k=(r["platform"],r["native_id"])
        if k not in native: native[k]=dict(r,query_ids=set())
        native[k]["query_ids"].add(r["query_id"])
    rs=list(native.values()); title_dois=defaultdict(set)
    for r in rs:
        t=(norm(r["title"]),r["year"])
        if r["doi"] and t[0] and t[1]: title_dois[t].add(r["doi"])
    groups=defaultdict(list)
    for r in rs:
        t=(norm(r["title"]),r["year"])
        ds=title_dois.get(t,set())
        k="doi:"+r["doi"] if r["doi"] else ("doi:"+next(iter(ds)) if t[0] and t[1] and len(ds)==1 else ("titleyear:"+t[0]+":"+str(t[1]) if t[0] and t[1] and not ds else "native:"+r["platform"]+":"+r["native_id"]))
        groups[k].append(r)
    out=[]
    for k,items in sorted(groups.items()):
        p=sorted(items,key=lambda x:(not bool(x["title"]),not bool(x["doi"]),x["platform"],x["native_id"]))[0]
        out.append({"record_id":k,"doi":k[4:] if k.startswith("doi:") else "","title":p["title"],"year":p["year"],"platforms":";".join(sorted({x["platform"] for x in items})),"native_ids":";".join(sorted(x["platform"]+":"+x["native_id"] for x in items)),"query_ids":";".join(sorted(set().union(*(x["query_ids"] for x in items)))),"types":";".join(sorted({x["type"] for x in items if x["type"]})),"url":p["url"],"screen":"unreviewed","campaign_id":"","title_year_doi_conflict":any(len(title_dois.get((norm(x["title"]),x["year"]),set()))>1 for x in items)})
    return rs,out

def tests():
    def r(p,i,d,t,y,q):return dict(platform=p,native_id=i,doi=d,title=t,year=y,query_id=q,type="",url="")
    x=[r("a","1","10.1234/a","A test",2020,"q1"),r("a","1","10.1234/a","A test",2020,"q2"),r("b","1","","A test",2020,"q3"),r("b","2","10.1234/b","Conflict",2020,"q3"),r("a","2","10.1234/c","Conflict",2020,"q1"),r("c","1","","Conflict",2020,"q4"),r("c","2","","Unknown",None,"q4")]
    a,b=merge(x)
    assert len(a)==6 and len(b)==5
    assert next(y for y in b if y["doi"]=="10.1234/a")["query_ids"]=="q1;q2;q3"
    assert sum(y["title_year_doi_conflict"] for y in b)==3
    assert doi("https://doi.org/10.1234/ABC")=="10.1234/abc"
def main():
    ap=argparse.ArgumentParser();ap.add_argument("--out",default="bat_vertical_search_receipt");ap.add_argument("--self-test",action="store_true");ap.add_argument("--only",nargs="+");a=ap.parse_args()
    tests()
    if a.self_test: print("dedup tests passed");return
    p=Path(a.out);p.mkdir(parents=True,exist_ok=True)
    selected=[q for q in CFG["queries"] if not a.only or q["id"] in a.only]
    if a.only and set(a.only)!={q["id"] for q in selected}: raise ValueError("unknown query ID")
    # Sequential rerun: avoid concurrent anonymous OpenAlex requests; no credential rotation.
    results=[]
    for j,q in enumerate(selected):
        results.append(harvest(q))
        if j+1<len(selected): time.sleep(2)
    records=[r for rr,_ in results for r in rr];logs=[l for _,l in results]
    native,unique=merge(records)
    seed=json.loads((ROOT/"basham_seed.json").read_text(encoding="utf8"))
    ds={r["doi"] for r in unique if r["doi"]}
    # DOI exact only: unresolved source DOIs remain unknown, not search failures.
    sent=[]
    for s in seed:
        d=doi(s["doi"])
        sent.append({"study_id":s["study_id"],"doi":d,"exact_doi_retrieved":d in ds if d else None,"reference":s["reference"]})
    known=[x for x in sent if x["doi"]]
    with (p/"candidates.csv").open("w",encoding="utf8",newline="") as f:
        fields=["record_id","doi","title","year","platforms","native_ids","query_ids","types","url","screen","campaign_id","title_year_doi_conflict"]
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(unique)
    with (p/"native_records.jsonl").open("w",encoding="utf8") as f:
        for r in native:f.write(json.dumps(dict(r,query_ids=sorted(r["query_ids"])),ensure_ascii=False)+"\n")
    (p/"query_receipts.json").write_text(json.dumps(logs,ensure_ascii=False,indent=2)+"\n",encoding="utf8")
    (p/"seed_recall.json").write_text(json.dumps(sent,ensure_ascii=False,indent=2)+"\n",encoding="utf8")
    summary={"status":"COMPLETE_SELECTED_QUERY_RETRIEVAL" if all(l["complete"] for l in logs) else "PARTIAL_SELECTED_QUERY_RETRIEVAL","retrieved_query_records":len(records),"unique_native_records":len(native),"deduplicated_bibliography_records":len(unique),"same_title_year_conflict_groups":sum(r["title_year_doi_conflict"] for r in unique),"basham_seed_total":len(seed),"basham_seed_valid_dois":len(known),"basham_seed_exact_doi_retrieved":sum(s["exact_doi_retrieved"] for s in known),"query_counts":[{k:v for k,v in l.items() if k!="pages"} for l in logs],"fulltext_eligible":None,"independent_campaign_count":None,"independent_landscape_count":None,"limitations":["No WoS/Scopus/SciELO/BDTD/LA Referencia export yet; no full-text screening or campaign deduplication.","Exact DOI and cautious title-year bibliographic deduplication only; no fuzzy merges.","Incomplete queries are not treated as zeros; totals are index-specific and may change.","Existing outcomes are development data, not prospective holdout."]}
    (p/"summary.json").write_text(json.dumps(summary,ensure_ascii=False,indent=2)+"\n",encoding="utf8")
    print("BAT_VERTICAL_SEARCH_SUMMARY "+json.dumps(summary,ensure_ascii=False),flush=True)
if __name__=="__main__": main()

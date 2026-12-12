"""Read-only bibliographic metadata audit. Does not fetch or redistribute article/data bytes."""
import csv,re,json,hashlib,pathlib,concurrent.futures,urllib.parse,time
import requests
from html.parser import HTMLParser
ROOT=pathlib.Path(__file__).parent
O=pathlib.Path("batter_bibliography_preflight");O.mkdir(exist_ok=True)
ledger=ROOT/"FIELD_SOURCE_LEDGER_v1.0.2.csv"
manuscript=ROOT/"MANUSCRIPT_EN_v1.0.6_geometry.md"
def blob(p):
 b=p.read_bytes()
 return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
assert blob(ledger)=="5464efb57a4ea15a6caf24d505cae6fd044f2a1c"
assert blob(manuscript)=="691b2e4d0fd70595202f562feca3c76464b405ca"
rows=list(csv.DictReader(ledger.open()))
primary=[r for r in rows if r["eligible_primary"].lower()=="true"]
groups={}
for r in primary:
 groups.setdefault(r["publication_group"],[]).append(r)
assert len(groups)==25 and len(primary)==26
refs=manuscript.read_text().split("## References (working)")[1]
doi_re=re.compile(r"10\.\d{4,9}/[^\s<>\"\]\)]+",re.I)
def doi(url):
 m=doi_re.search(url)
 return m.group(0).rstrip(".,;") if m else None
def primary_doi(rr):
 if rr[0]["method"]=="capture" and rr[0]["forest"]=="Amana":return "10.1093/czoolo/56.4.469"
 return doi(rr[0]["source_url"])
def req(url):
 r=requests.get(url,timeout=(7,20),headers={"User-Agent":"Academic bibliographic metadata verification","Accept":"application/json,text/html;q=0.9"})
 r.raise_for_status()
 return r
def clean(x):
 return re.sub(r"<[^>]+>","",str(x or "")).strip()
def cross(d):
 r=req("https://api.crossref.org/works/"+urllib.parse.quote(d,safe="/"))
 m=r.json()["message"]
 def date(k):return m.get(k,{}).get("date-parts",[[]])[0]
 return {"service":"Crossref","doi":m["DOI"],"title":clean((m.get("title") or [""])[0]),"authors":[{"given":a.get("given"),"family":a.get("family"),"name":a.get("name")} for a in m.get("author",[])],"published":date("published"),"online":date("published-online"),"print":date("published-print"),"issued":date("issued"),"journal":(m.get("container-title") or [""])[0],"volume":m.get("volume"),"issue":m.get("issue"),"pages":m.get("page"),"article_number":m.get("article-number"),"publisher":m.get("publisher"),"type":m.get("type"),"license_metadata":m.get("license",[]),"url":m.get("URL"),"relation":m.get("relation",{})}
def datacite(d):
 r=req("https://api.datacite.org/dois/"+urllib.parse.quote(d,safe="/"))
 m=r.json()["data"]["attributes"]
 return {"service":"DataCite","doi":m["doi"],"title":clean((m.get("titles") or [{}])[0].get("title")),"authors":m.get("creators",[]),"publication_year":m.get("publicationYear"),"dates":m.get("dates",[]),"publisher":m.get("publisher"),"types":m.get("types"),"rights_metadata":m.get("rightsList",[]),"url":m.get("url"),"related_identifiers":m.get("relatedIdentifiers",[])}
def lookup(d):
 errors=[]
 for f in ([datacite,cross] if d.lower().startswith(("10.5061/","10.5281/","10.6084/")) else [cross,datacite]):
  try:
   a=f(d)
   assert a["doi"].lower()==d.lower()
   return {"status":"metadata_retrieved","metadata":a,"errors":errors}
  except Exception as e:errors.append(repr(e))
 return {"status":"unresolved","errors":errors}
class Head(HTMLParser):
 def __init__(self):
  super().__init__();self.meta={};self.in_title=False;self.title=""
 def handle_starttag(self,tag,attrs):
  a=dict(attrs)
  if tag=="meta":
   k=a.get("name") or a.get("property") or a.get("itemprop")
   if k and a.get("content") and (k.startswith(("citation_","DC.","dc.","og:")) or k in ["title","author"]):self.meta.setdefault(k,[]).append(a["content"])
  if tag=="title":self.in_title=True
 def handle_endtag(self,tag):
  if tag=="title":self.in_title=False
 def handle_data(self,s):
  if self.in_title:self.title+=s
def handle(url):
 if url.lower().endswith(".pdf"):return {"status":"manual_check_required","url":url,"reason":"PDF not downloaded by metadata audit"}
 try:
  r=req(url);p=Head();p.feed(r.text)
  return {"status":"html_metadata_retrieved","url":url,"final_url":r.url,"html_title":p.title,"meta":p.meta}
 except Exception as e:return {"status":"unresolved","url":url,"error":repr(e)}
ds=sorted(set([primary_doi(rr) for rr in groups.values() if primary_doi(rr)]+[doi(x) for x in refs.splitlines() if doi(x)]),key=str.lower)
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as e:
 md=dict(zip(ds,e.map(lookup,ds)))
out=[]
for k,rr in groups.items():
 r=rr[0];d=primary_doi(rr);meta=md[d] if d else handle(r["external_metadata_url"] or r["source_url"])
 out.append({"publication_group":k,"method":r["method"],"forest":r["forest"],"conditions":[a["condition"] for a in rr],"archived_citation":r["source_citation"],"archived_url":r["source_url"],"archived_rights":r["source_rights"],"metadata_doi":d,"lookup":meta})
result={"source_panels":len(primary),"publication_groups":len(groups),"primary":out,"working_bibliography":[{"archived_entry":x.strip(),"doi":doi(x),"lookup":md[doi(x)]} for x in refs.splitlines() if doi(x)],"doi_results":md,"note":"Successful DOI/HTML retrieval is not source identity, field-data verification or redistribution permission. Manual source-match adjudication required."}
(O/"RESULT.json").write_text(json.dumps(result,ensure_ascii=False,indent=2))
# Emit complete metadata for small primary / working-bibliography crosswalk.
print("RESULT="+json.dumps(result,ensure_ascii=True,separators=(",",":")),flush=True)

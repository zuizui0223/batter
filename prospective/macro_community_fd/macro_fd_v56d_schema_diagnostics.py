"""V56D: exact-byte source schema diagnostics only, no geographic admission or fitting."""
import collections as C
import hashlib,io,json,re
from pathlib import Path,PurePosixPath
import zipfile,requests
from macro_fd_v56_event_archive_bridge import (schema,records,present,norm,number,day,method,roster,https,SOURCES,pinned_json)

OUT=Path("macro_fd_v56d_result.json")
PRIOR="befff1ffefa2e89992f2a51668bb50e4a386f291370791cdfc88a40012fb7360"
ZIP="45eb58d0073b69592c8be6b27d93c7df962d95c07a6310634a4f4ed8d8e474be"
# Diagnostic only; these expressions do not change the frozen V56 classifier.
WORDS={
 "listening_point":r"pontos? de escuta|puntos? de escucha|listening points?",
 "acoustic":r"ac[uú]stic|ultraso|echolocat|ecolocaliza|detector|grabaci[oó]n|recording|audio",
 "mist_net":r"mist[ -]?net|red(?:es)? de (?:niebla|neblina)|rede(?:s)? de neblina|red(?:es)? de captura",
 "capture":r"captur|harp trap|anillamiento|ringing",
 "visual":r"visual|observaci[oó]n directa|observa[cç][aã]o direta",
}
def save(o):
 OUT.write_text(json.dumps(o,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
 print("V56D",o["status"],flush=True)
def cat(x):
 s=str(x or "").strip()
 if not present(s):return "<missing>"
 # Schema category strings only: no free-text remarks or location fields.
 return s[:120]
def nameformat(r):
 g,e=r.get("genus",""),r.get("specificEpithet","")
 a=norm(g+" "+e) if present(g) and present(e) else ""
 b=norm(r.get("scientificName",""))
 pat=r"[a-z][a-z.-]*_[a-z][a-z.-]*"
 return a if re.fullmatch(pat,a) else None,b if re.fullmatch(pat,b) else None
def audit(z,names):
 assert z.testzip() is None
 meta=[n for n in z.namelist() if PurePosixPath(n).name=="meta.xml"];assert len(meta)==1
 ss=schema(z,meta[0]);core=[s for s in ss if s["kind"]=="core"];assert len(core)==1 and core[0]["rowType"].casefold()=="event"
 ext=[s for s in ss if s["kind"]=="extension" and s["rowType"].casefold()=="occurrence"];assert ext
 ev=C.Counter();proto=C.Counter();oc=C.Counter();cats=C.defaultdict(C.Counter)
 rank_names=C.defaultdict(set);rank_matches=C.Counter();matched=set();qual=C.Counter()
 for _,r in records(z,core[0],"id"):
  ev["events"]+=1
  d=str(r.get("eventDate","")).strip()
  ev["exact_day"]+=int(day(d) is not None)
  ev["date_interval"]+=int("/" in d)
  ev["same_day_interval"]+=int("/" in d and len(d.split("/"))==2 and day(d.split("/")[0]) is not None and day(d.split("/")[0])==day(d.split("/")[1]))
  p=str(r.get("samplingProtocol",""));proto[method(p)]+=1
  for k,rx in WORDS.items():ev["protocol_term_"+k]+=int(bool(re.search(rx,p,re.I)))
 for s in ext:
  for _,r in records(z,s,"coreid"):
   if str(r.get("order","")).strip().casefold()!="chiroptera":continue
   oc["explicit_bat_rows"]+=1
   rank=cat(r.get("taxonRank"))
   for k in ("taxonRank","occurrenceStatus","organismQuantityType","basisOfRecord"):
    cats[k][cat(r.get(k))]+=1
   a,b=nameformat(r)
   oc["explicit_genus_epithet_binomial"]+=int(a is not None)
   oc["exact_scientificName_binomial"]+=int(b is not None)
   if a and b:oc["name_field_disagreement"]+=int(a!=b)
   n=a or b
   if n:
    rank_names[rank].add(n)
    if n in names:
     matched.add(n);rank_matches[rank]+=1
     for k in ("individualCount","organismQuantity"):
      v=number(r.get(k));qual[k+"_positive"]+=int(v is not None and v>0)
     qual["qualifier_nonblank"]+=int(present(r.get("identificationQualifier")))
   for k in ("individualCount","organismQuantity"):
    v=number(r.get(k));oc[k+"_numeric"]+=int(v is not None);oc[k+"_positive"]+=int(v is not None and v>0)
 return {"events":dict(ev),"frozen_protocol_classifier":dict(proto),"occurrences":dict(oc),
  "categories":{k:dict(v) for k,v in cats.items()},"exact_binomial_species_by_raw_rank":{k:len(v) for k,v in rank_names.items()},
  "trait_match_rows_by_raw_rank":dict(rank_matches),"trait_match_names_ignoring_rank_diagnostic":sorted(matched),"trait_match_quantity_diagnostic":dict(qual)}
def main():
 o={"status":"START","scope":"raw schema vocabulary only; not a new eligibility or ecological result","sources":{},"previous_v56_result_sha256":PRIOR}
 save(o)
 try:
  p=pinned_json(15451106687,ZIP,"macro_fd_v56_result.json",PRIOR)
  assert p["status"]=="SOURCE_CENSUS_COMPLETE" and not p["programme_support_pass"]
  names,_=roster()
  for key in SOURCES:
   prev=p["sources"][key];r={"status":"START"};o["sources"][key]=r
   try:
    with requests.get(prev["archive_url"],stream=True,timeout=(20,90)) as resp:
     r["http"]=resp.status_code;resp.raise_for_status()
     b=bytearray()
     for c in resp.iter_content(65536):
      b.extend(c);assert len(b)<=prev["archive_bytes"],"archive size changed"
    h=hashlib.sha256(b).hexdigest();assert len(b)==prev["archive_bytes"] and h==prev["archive_sha256"],"archive version changed"
    r["archive_sha256"]=h
    with zipfile.ZipFile(io.BytesIO(b)) as z:r["diagnostics"]=audit(z,names)
    r["status"]="COMPLETE"
   except Exception as e:
    r["status"]="SOURCE_STOP";r["error_type"]=type(e).__name__
    if isinstance(e,AssertionError):r["validation"]=str(e)[:150]
   save(o)
  o["status"]="COMPLETE" if all(r["status"]=="COMPLETE" for r in o["sources"].values()) else "PARTIAL"
  save(o)
 except Exception as e:
  o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()

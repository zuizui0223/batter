"""D03: MDD v2.5 nomenclatural candidates only; no biological trait reassignment."""
import collections as C
import csv
import hashlib
import io
import json
import os
import re
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from d02_trait_coverage import PINS,member,norm

OUT=Path("d03_taxonomy_result.json")
CONTRACT="27ae276dd01e5661b79420ecf7fa2a674ca60ebf"
MDD={
 "MDD_v2.5_6904species.csv":("533e662fd5b8f66a5f56c191e7efac44",12*1024**2),
 "Species_Syn_v2.5.csv":("018ab2df0e2f18b7aa032965511e3e11",80*1024**2),
 "META_v2.5.csv":("2c013cde9933dd2b7dd93e990df49006",1024**2),
}
ART={"acoustic":15310012081,"wing":15069663941,"maps":15431971976,"mask":15396445256}
MISSING={"","na","nan","null","none","n/a"}
NOTE=re.compile(r"\bsplit\w*|\blump\w*|synonymiz\w*|synonymis\w*|revalidat\w*|species complex|cryptic",re.I)

def save(o):
 OUT.write_text(json.dumps(o,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
 print("D03",o["status"],flush=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def clean(x):return str(x or "").strip()
def key(x):return "_".join(clean(x).casefold().replace("_"," ").split())
def header(x):
 x=re.sub("[^a-z0-9]","",str(x).casefold())
 return x[3:] if x.startswith("mdd") else x
def field(d,choices,required=True):
 hit=[c for c in d.columns if header(c) in choices]
 assert len(hit)<=1,("ambiguous columns",choices,hit)
 if required:assert len(hit)==1,("missing column",choices)
 return hit[0] if hit else None
def bounded_get(url,cap,headers=None):
 with requests.get(url,headers=headers or {},stream=True,timeout=(20,120)) as r:
  r.raise_for_status()
  assert r.url.startswith("https://")
  b=bytearray()
  for x in r.iter_content(1024**2):
   b.extend(x);assert len(b)<=cap,"byte cap"
 return bytes(b)
def acquire(o):
 work=Path("d03_inputs");work.mkdir(exist_ok=True)
 raw={}
 for k,i in ART.items():
  name,h,_,_=PINS[k]
  b=bounded_get(f"https://api.github.com/repos/zuizui0223/batter/actions/artifacts/{i}/zip",10*1024**2,
    {"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"})
  assert sha(b)==h
  (work/name).write_bytes(b);raw[k]=member(work,PINS[k])
 o["input_archives_verified"]=True
 return raw
def mdd_acquire(o):
 d={}
 o["mdd_sources"]={}
 for fn,(md5,cap) in MDD.items():
  url="https://zenodo.org/records/21654811/files/"+fn+"?download=1"
  r={"url":url,"status":"START","publisher_md5":md5};o["mdd_sources"][fn]=r;save(o)
  try:b=bounded_get(url,cap)
  except requests.HTTPError as e:
   r["status"]="HTTP_STOP";r["http"]=e.response.status_code;save(o);raise
  assert hashlib.md5(b).hexdigest()==md5,("published MD5 mismatch",fn)
  r.update(status="VERIFIED",bytes=len(b),sha256=sha(b))
  d[fn]=pd.read_csv(io.BytesIO(b),dtype=str,keep_default_na=False,encoding="utf-8-sig")
  r["rows"]=len(d[fn]);r["headers"]=list(d[fn].columns);save(o)
 return d
def tokens(x):return {s.strip().casefold() for s in re.split(r"[|;,]",x) if s.strip()}
def main():
 o={"status":"START","contract":CONTRACT,"scope":"Nomenclatural coverage only; no taxon concept reassignment, ecological outcomes, pair re-ranking, or survey analysis"}
 save(o)
 try:
  raw=acquire(o)
  a=pd.read_csv(io.BytesIO(raw["acoustic"]));w=pd.read_csv(io.BytesIO(raw["wing"]))
  A=set(norm(a.Species));W=set(norm(w["scientificName.iucn"]))
  assert len(a)==len(A)==329 and len(w)==len(W)==280 and len(A&W)==164
  for d,cols in [(a,["PF","Call  Dur","BM","Band"]),(w,["AR","WL_N_m2"])]:
   v=d[cols].apply(pd.to_numeric,errors="coerce").to_numpy(float)
   assert (np.isfinite(v)&(v>0)).all()
  with np.load(io.BytesIO(raw["maps"]),allow_pickle=False) as m,np.load(io.BytesIO(raw["mask"]),allow_pickle=False) as f:
   names=m["names"].astype(str);OLD=set(names);assert len(OLD)==160 and OLD<=A&W
   grid="863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f"
   assert str(m["grid_sha256"])==grid and sha(np.c_[f["row"],f["col"],f["region"]].astype("<i4").tobytes())==grid
   assert list(f["regions"])==["Europe","North_America","East_Asia","South_America","Africa","Australasia"]
   region=f["region"]==1;assert region.sum()==28257
   NA=set(names[(m["guard24"][:,region]==1).any(1)]);assert len(NA)==35
  wanted=A|W|OLD
  o["source_counts"]={"acoustic":len(A),"wing":len(W),"exact_joint":len(A&W),"old_mapped":len(OLD),"old_NA":len(NA)}
  o["status"]="MDD_ACQUISITION";save(o)
  dfs=mdd_acquire(o)
  s=dfs["MDD_v2.5_6904species.csv"];sy=dfs["Species_Syn_v2.5.csv"]
  assert len(s)==6904
  sc={k:field(s,v) for k,v in {
   "id":{"id","speciesid"},"name":{"sciname","scientificname"},"order":{"order"},
   "extinct":{"extinct"},"domestic":{"domestic"},
   "countries":{"countrydistribution"},"continents":{"continentdistribution"},"notes":{"taxonomynotes"}}.items()}
  yc={k:field(sy,v) for k,v in {
   "id":{"speciesid"},"genus":{"genus"},"epithet":{"specificepithet"},"subspecific":{"subspecificepithet"},
   "validity":{"validity"},"status":{"nomenclaturestatus"},"order":{"order"}}.items()}
  o["field_mapping"]={"checklist":sc,"synonyms":yc}
  assert s[sc["id"]].is_unique and s[sc["id"]].str.fullmatch(r"\d+").all()
  assert set(s[sc["extinct"]].str.strip())<={"0","1"} and set(s[sc["domestic"]].str.strip())<={"0","1"}
  allids=set(s[sc["id"]])
  bat=s[s[sc["order"]].str.casefold().eq("chiroptera")&s[sc["extinct"]].eq("0")&s[sc["domestic"]].eq("0")]
  species={}
  for _,r in bat.iterrows():
   i=r[sc["id"]]
   species[i]={"accepted":key(r[sc["name"]]),"countries":r[sc["countries"]],"continents":r[sc["continents"]],
    "north_america":bool("north america" in tokens(r[sc["continents"]])),
    "split_lump_note":bool(NOTE.search(r[sc["notes"]]))}
  assert len({v["accepted"] for v in species.values()})==len(species)
  candidates=C.defaultdict(set);evidence=C.defaultdict(list);unresolved=C.Counter()
  # Include all accepted name records first, so a conflicting synonym never overrides them.
  for _,r in s.iterrows():
   n=key(r[sc["name"]]);i=r[sc["id"]]
   if n in wanted:
    candidates[n].add(i);evidence[n].append({"id":i,"validity":"accepted_checklist","status":"accepted_name"})
  for _,r in sy.iterrows():
   if clean(r[yc["subspecific"]]).casefold() not in MISSING:continue
   n=key(clean(r[yc["genus"]])+" "+clean(r[yc["epithet"]]))
   if n not in wanted:continue
   i=clean(r[yc["id"]]);rec={"id":i,"validity":r[yc["validity"]],"status":r[yc["status"]]}
   evidence[n].append(rec)
   if i not in allids:unresolved[n]+=1
   else:candidates[n].add(i)
  mapping={};diagnostic={}
  for n in sorted(wanted):
   ids=sorted(candidates[n]);ok=len(ids)==1 and ids[0] in species and unresolved[n]==0
   diagnostic[n]={"ids":ids,"unresolved_records":unresolved[n],"evidence":sorted(evidence[n],key=lambda z:(z["id"],z["status"],z["validity"])),"unique_candidate":ok}
   if ok:mapping[n]=ids[0]
  o["name_diagnostics"]=diagnostic
  def invert(names):
   d=C.defaultdict(list)
   for n in sorted(names):
    if n in mapping:d[mapping[n]].append(n)
   return d
  aa,ww,oo,nn=map(invert,[A,W,OLD,NA])
  j=set(aa)&set(ww)
  one={i for i in j if len(aa[i])==len(ww[i])==1}
  o["mdd_counts"]={"extant_wild_bat_ids":len(species),"acoustic_unique_mapped_names":sum(n in mapping for n in A),
   "wing_unique_mapped_names":sum(n in mapping for n in W),"old_unique_mapped_names":sum(n in mapping for n in OLD),
   "old_unique_ids":len(oo),"old_NA_unique_ids":len(nn),"joint_candidate_ids_before_collisions":len(j),
   "one_to_one_candidate_joint_ids":len(one),"one_to_one_exact_original_names":sum(aa[i]==ww[i] for i in one),
   "one_to_one_nonexact_original_names":sum(aa[i]!=ww[i] for i in one)}
  o["source_collisions"]={i:{"acoustic":aa[i],"wing":ww[i],"accepted":species[i]["accepted"]} for i in sorted(j-one)}
  def conservative_name(n,i):
   v=species[i];ev=evidence[n]
   if v["split_lump_note"]:return False
   if n==v["accepted"]:return True
   return n.split("_")[-1]==v["accepted"].split("_")[-1] and any(
    key(x["status"])=="name_combination" and x["id"]==i for x in ev)
  rows=[]
  for i in sorted(one,key=lambda i:species[i]["accepted"]):
   x,y=aa[i][0],ww[i][0];rows.append({"id":i,"acoustic_name":x,"wing_name":y,**species[i],
    "exact_source_pair":x==y,"new_to_mapped_ids":i not in oo,
    "conservative_name_candidate":conservative_name(x,i) and conservative_name(y,i)})
  o["joint_candidates"]=rows
  new=[r for r in rows if r["new_to_mapped_ids"]]
  o["new_candidates"]=new
  o["new_candidate_summary"]={"global":len(new),"north_america":sum(r["north_america"] for r in new),
   "north_america_nonexact":sum(r["north_america"] and not r["exact_source_pair"] for r in new),
   "north_america_conservative_name_candidate":sum(r["north_america"] and r["conservative_name_candidate"] for r in new),
   "old_mapping_incomplete":sum(n not in mapping for n in OLD)}
  o["status"]="NOMENCLATURAL_CANDIDATES_COMPLETE"
  save(o)
 except Exception as e:
  o["last_status"]=o["status"];o["status"]="SOURCE_OR_SCHEMA_STOP";o["error_type"]=type(e).__name__
  if isinstance(e,(AssertionError,KeyError,ValueError)):o["error"]=str(e)[:500]
  save(o);raise
if __name__=="__main__":main()

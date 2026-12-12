"""Read-only source pin audit. Every claim's historical source location is preserved."""
import csv,json,hashlib,os,pathlib,re,posixpath,subprocess,concurrent.futures,urllib.parse,time
import requests
ROOT=pathlib.Path('manuscripts/forest_structure_resources')
BASE="94b1334d436930e0075c178aa8827f2cea8f442e"
O=pathlib.Path("batter_review_index");O.mkdir(exist_ok=True)
repo=os.environ.get("GITHUB_REPOSITORY","zuizui0223/batter")
token=os.environ["GITHUB_TOKEN"]
HEAD={"Authorization":"Bearer "+token,"Accept":"application/vnd.github+json","X-GitHub-Api-Version":"2022-11-28"}
def blob(p):
 b=p.read_bytes()
 return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
pins={"NDT_SOURCE_LEDGER_v0.9.csv":"33d51e0963d526497929be99953f83b208b644ae","RESOURCE_ACCESS_LEDGER_v0.8.csv":"bdd6f44a3080202e6edea93fea5c318ebd5d9537","LINEAGE_TRANSFER_LEDGER_v0.7.csv":"22362f03956fdc0c229b2e3092ef6baa5b8f2082","EVIDENCE_LEDGER_v0.4.csv":"a9e722d513f72a51906c455f0614248f18981301","PCC_EVIDENCE_LEDGER_v0.6.csv":"4c0aec2e40148794fbefac3e427077164a725b5e","HISTORICAL_COVERAGE_v0.9.8.csv":"ed47394f8a82b4b0d956be6b186d76424dbca200"}
for p,h in pins.items():assert blob(ROOT/p)==h,p
rows=[]
for p in list(pins)[:-1]:
 for d in csv.DictReader((ROOT/p).open()):
  ref=d.get("source_commit") or d.get("source_ref") or BASE
  path=d.get("source_path")
  if not path:continue
  rows.append({"ledger":p,"id":d.get("id") or d.get("claim_id"),"path":path,"ref":ref,"expected_blob":d.get("source_blob") or d.get("git_blob") or None,"ref_from_ledger":bool(d.get("source_commit") or d.get("source_ref"))})
# Relative files and exact commit links in manuscript and active supplements.
docs=["MANUSCRIPT_EN_v1.0.7_geometry.md","GEOMETRY_SUPPLEMENT_v1.0.md","GEOMETRY_UPDATE_20261211.md","GEOMETRY_UPDATE_20261212.md","NDT_SUPPLEMENT_EN_v0.9.md","SUBMISSION_PREFLIGHT_v1.0.7.md"]
links=[]
pat=re.compile(r"\[([^\]]+)\]\(([^)]+)\)")
for name in docs:
 for label,url in pat.findall((ROOT/name).read_text()):
  m=re.match(r"https://github.com/"+re.escape(repo)+r"/blob/([0-9a-f]{40})/(.+)",url)
  if m:ref,path=m.groups();path=path.split("#")[0]
  elif not re.match(r"https?://|mailto:|#",url):
   ref=BASE;path=posixpath.normpath(str(ROOT)+"/"+url.split("#")[0])
  else:continue
  links.append({"ledger":name,"id":label,"path":path,"ref":ref,"expected_blob":None,"ref_from_ledger":True})
allrows=rows+links
def local(ref,p):
 try:
  return subprocess.check_output(["git","rev-parse",ref+":"+p],stderr=subprocess.DEVNULL,text=True).strip()
 except subprocess.CalledProcessError:return None
def get(key):
 ref,path=key
 sha=local(ref,path)
 if sha and re.fullmatch("[0-9a-f]{40}",sha):return {"actual_blob":sha,"via":"git"}
 url="https://api.github.com/repos/"+repo+"/contents/"+urllib.parse.quote(path,safe="/")
 try:
  r=requests.get(url,params={"ref":ref},headers=HEAD,timeout=(8,25))
  if r.status_code!=200:return {"http":r.status_code,"error":r.reason}
  d=r.json()
  if not isinstance(d,dict) or not d.get("sha"):return {"error":"not a file response"}
  return {"actual_blob":d["sha"],"via":"GitHub contents"}
 except Exception as e:return {"error":type(e).__name__}
keys=sorted(set((x["ref"],x["path"]) for x in allrows))
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex: found=dict(zip(keys,ex.map(get,keys)))
for row in allrows:
 row.update(found[(row["ref"],row["path"])])
 actual=row.get("actual_blob")
 row["status"]=("matched" if row["expected_blob"]==actual else "blob_mismatch") if actual and row["expected_blob"] else ("path_resolved" if actual else "unresolved")
# PCC rows without historical ref: retain current-tree mismatch, don't pretend it is the old pin.
from collections import Counter
result={"base":BASE,"rows":allrows,"counts":dict(Counter(x["status"] for x in allrows)),"ledger_counts":{k:dict(Counter(x["status"] for x in allrows if x["ledger"]==k)) for k in sorted(set(x["ledger"] for x in allrows))},"unique_targets":len(keys),"historical_coverage_count":sum(1 for _ in csv.DictReader((ROOT/"HISTORICAL_COVERAGE_v0.9.8.csv").open())),"limitations":"Path/blob existence only; no raw extraction, model replay, rights certification or evidence independence. Historical placement is legacy."}
(O/"REPRODUCIBILITY_INDEX.json").write_text(json.dumps(result,indent=2,ensure_ascii=False))
print("AUDIT="+json.dumps(result,ensure_ascii=True,separators=(",",":")),flush=True)
# export only editorial and provenance index material, not original third-party source data
names=docs+list(pins)+["FIGURE_CAPTIONS_v1.0.6_geometry.md","FIGURE_BUILD_RECEIPT_v1.0.6_geometry.json","PRIMARY_SOURCE_BIBLIOGRAPHY_v1.0.7.md","PRIMARY_SOURCE_BIBLIOGRAPHY_v1.0.7.csv","FIELD_SOURCE_LEDGER_v1.0.2.csv"]
for n in names:(O/n).write_bytes((ROOT/n).read_bytes())

"""Exact public Jung & Threlfall supplement admission; no trait outcome fitting."""
import hashlib,json,os,re
from pathlib import Path
from urllib.parse import urlsplit
import requests

OUT=Path("guild_source_receipt.json")
FILE=12702617
COLLECTION=4188098
CAP=12*1024**2
ROOT="https://api.figshare.com/v2"
o={"status":"START","design_commit":"bb0c10bdadcd1b5600bafbdd4541227ef110ebdf","collection":COLLECTION,"file":FILE,"scope":"Source identity/bytes only; no guild parsing or statistical analysis"}
def save():
 OUT.write_text(json.dumps(o,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
 print("GUILD_SOURCE",o["status"],flush=True)
def fetch(url,params=None,cap=CAP,kind="api"):
 with requests.get(url,params=params,stream=True,timeout=(15,60)) as r:
  o.setdefault("requests",[]).append({"kind":kind,"host":urlsplit(url).hostname,"http":r.status_code})
  r.raise_for_status()
  assert urlsplit(r.url).scheme=="https","non-HTTPS response"
  n=int(r.headers.get("Content-Length") or 0)
  assert n<=cap,"content-size cap"
  b=bytearray()
  for x in r.iter_content(65536):
   b.extend(x);assert len(b)<=cap,"stream cap"
 return bytes(b)
def main():
 c=json.loads(fetch(f"{ROOT}/collections/{COLLECTION}"))
 assert c["id"]==COLLECTION and str(c.get("doi","")).lower().startswith("10.6084/m9.figshare.c.4188098")
 o["collection_metadata"]={k:c.get(k) for k in ("id","title","doi","version","published_date","url_public_html")}
 o["status"]="COLLECTION_VERIFIED";save()
 articles=json.loads(fetch(f"{ROOT}/collections/{COLLECTION}/articles",params={"page_size":100,"page":1}))
 assert isinstance(articles,list) and 0<len(articles)<100,"collection inventory not uniquely bounded"
 o["article_ids"]=[a["id"] for a in articles]
 matches=[]
 for a in articles:
  j=json.loads(fetch(f"{ROOT}/articles/{a['id']}"))
  for f in j.get("files",[]):
   if f["id"]==FILE:matches.append((j,f))
 assert len(matches)==1,"requested file not unique in published collection"
 j,f=matches[0]
 lic=j.get("license")
 o["article"]={k:j.get(k) for k in ("id","title","doi","version","published_date","url_public_html")}
 o["article"]["license"]=lic
 o["file_metadata"]={k:f.get(k) for k in ("id","name","size","computed_md5","supplied_md5","is_link_only")}
 assert f.get("is_link_only") is not True and 0<int(f["size"])<=CAP
 u=f["downloadUrl"] if "downloadUrl" in f else f["download_url"]
 p=urlsplit(u)
 assert p.scheme=="https" and p.hostname in {"figshare.com","api.figshare.com","ndownloader.figshare.com","rs.figshare.com"} and not p.username and not p.password
 o["download_url"]=u
 o["status"]="PUBLIC_FILE_IDENTIFIED";save()
 b=fetch(u,cap=int(f["size"]),kind="public_original")
 assert len(b)==int(f["size"]),"size mismatch"
 h=hashlib.md5(b).hexdigest()
 for k in ("computed_md5","supplied_md5"):
  if f.get(k):assert h==f[k].lower(),"MD5 mismatch"
 name=Path(f["name"]).name
 assert name==f["name"] and re.fullmatch(r"[^/\\\x00]+",name)
 o["source_receipt"]={"filename":name,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"md5":h,
 "file_signature_hex":b[:8].hex(),"publisher_md5_verified":bool(f.get("computed_md5") or f.get("supplied_md5"))}
 # Original files are included only if the explicit article license permits redistribution.
 license_name=(lic or {}).get("name","") if isinstance(lic,dict) else str(lic or "")
 if re.search(r"CC BY|CC0|Creative Commons Attribution",license_name,re.I) and not re.search(r"NC|ND|NonCommercial|NoDerivatives",license_name,re.I):
  p=Path("guild_original");p.mkdir(exist_ok=True);(p/name).write_bytes(b)
  o["original_in_artifact"]=True
 else:o["original_in_artifact"]=False
 o["status"]="SOURCE_BYTES_VERIFIED";save()
if __name__=="__main__":
 save()
 try:main()
 except Exception as e:
  o["last_status"]=o["status"];o["status"]="SOURCE_STOP";o["error_type"]=type(e).__name__
  if isinstance(e,(AssertionError,KeyError,ValueError)):o["validation"]=str(e)[:200]
  save()

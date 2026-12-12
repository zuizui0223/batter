import requests,json,pathlib,hashlib,io,zipfile,csv,concurrent.futures
O=pathlib.Path("independent_prey_intake");O.mkdir(exist_ok=True)
def get(url,cap=24*1024*1024):
 with requests.get(url,timeout=(10,25),stream=True,headers={"User-Agent":"Academic public data verification"}) as r:
  r.raise_for_status();b=bytearray()
  for c in r.iter_content(65536):
   b.extend(c)
   if len(b)>cap:raise ValueError("size cap")
  return bytes(b)
receipt=[]
try:
 raw=get("https://api.figshare.com/v2/articles/24420139/versions/1")
 d=json.loads(raw);(O/"manifest.json").write_bytes(raw)
 print("MANIFEST="+json.dumps({k:d.get(k) for k in ["title","version","doi","files","license"]}),flush=True)
 for f in d["files"]:
  a={"name":f["name"],"id":f["id"],"size":f["size"]}
  try:
   if f["size"]>24*1024*1024:raise ValueError("file too large")
   b=get(f["downloadUrl"] if "downloadUrl" in f else f["download_url"])
   assert len(b)==f["size"],"size mismatch"
   if f.get("computed_md5"):assert hashlib.md5(b).hexdigest()==f["computed_md5"],"MD5 mismatch"
   a["sha256"]=hashlib.sha256(b).hexdigest();(O/pathlib.Path(f["name"]).name).write_bytes(b)
   def inspect(name,buf):
    if name.lower().endswith((".csv",".tsv",".txt",".r",".md",".rmd")):
     s=buf.decode("utf-8-sig",errors="replace")
     return {"name":name,"bytes":len(buf),"lines":len(s.splitlines()),"head":s[:4000] if name.lower().endswith((".r",".rmd",".md",".txt")) else "\n".join(s.splitlines()[:4])}
    return {"name":name,"bytes":len(buf)}
   if zipfile.is_zipfile(io.BytesIO(b)):
    with zipfile.ZipFile(io.BytesIO(b)) as z:
     assert z.testzip() is None
     a["members"]=[inspect(x.filename,z.read(x)) for x in z.infolist() if not x.is_dir() and x.file_size<12*1024*1024]
   else:a["schema"]=inspect(f["name"],b)
  except Exception as e:a["error"]=repr(e)
  receipt.append(a)
except Exception as e:receipt.append({"manifest_error":repr(e)})
(O/"receipt.json").write_text(json.dumps(receipt,indent=2,ensure_ascii=True))
print("RECEIPT="+json.dumps(receipt,ensure_ascii=True),flush=True)

import requests, hashlib, json, io, zipfile, pathlib, urllib.parse, re, gzip, base64, concurrent.futures
import openpyxl
O=pathlib.Path("vertical_prey_intake");O.mkdir(exist_ok=True)
cap=6*1024*1024
receipt=[]
def get(url):
 try:
  with requests.get(url,timeout=(8,15),stream=True,headers={"User-Agent":"Academic public data verification","Accept":"*/*"}) as r:
   a={"url":url,"final_url":r.url,"status":r.status_code,"content_type":r.headers.get("content-type"),"declared_bytes":r.headers.get("content-length")}
   if r.status_code!=200:return a,None
   if a["declared_bytes"] and int(a["declared_bytes"])>cap:return {**a,"stop":"size cap"},None
   buf=bytearray()
   for c in r.iter_content(65536):
    buf.extend(c)
    if len(buf)>cap:return {**a,"stop":"size cap"},None
   return {**a,"bytes":len(buf),"sha256":hashlib.sha256(buf).hexdigest()},bytes(buf)
 except Exception as e:return {"url":url,"error":repr(e)},None
def save_data(tag,b,a):
 if not b:return
 if not b.startswith(b"PK\x03\x04"):
  a["signature"]=b[:16].hex()
  return
 try:
  with zipfile.ZipFile(io.BytesIO(b)) as z:
   if "xl/workbook.xml" not in z.namelist():
    a["zip_members"]=z.namelist()[:30];return
   if z.testzip() is not None:raise ValueError("ZIP CRC")
  w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
  a["sheets"]=[]
  (O/(tag+".xlsx")).write_bytes(b)
  for i,sh in enumerate(w):
   rows=list(sh.values);x={"sheet":sh.title,"rows":rows};p=json.dumps(x,default=str,ensure_ascii=True)
   a["sheets"].append({"name":sh.title,"rows":len(rows),"cols":sh.max_column,"head":rows[:5]})
   (O/(tag+"_"+str(i)+".json")).write_text(p)
   if len(p)<500000:
    # compress exact table as a transport alternative, no filtering or outcome scoring.
    print("TABLE_GZIP_B64 "+tag+" "+str(i)+" "+base64.b64encode(gzip.compress(p.encode(),mtime=0)).decode(),flush=True)
 except Exception as e:a["parse_error"]=repr(e)
def dryad():
 base="https://datadryad.org"
 result=[]
 def j(url):
  a,b=get(urllib.parse.urljoin(base,url));result.append(a)
  if b is None:raise RuntimeError(str(a))
  return json.loads(b)
 try:
  d=j("/api/v2/datasets/"+urllib.parse.quote("10.5061/dryad.q88pm45",safe=""))
  v=j(d["_links"]["stash:versions"]["href"])["_embedded"]["stash:versions"]
  v=sorted(v,key=lambda x:x.get("versionNumber",0))[-1]
  fs=j(v["_links"]["stash:files"]["href"])["_embedded"]["stash:files"]
  (O/"symes_manifest.json").write_text(json.dumps(fs,indent=2))
  for i,f in enumerate(fs):
   if not f["path"].lower().endswith(".xlsx") or f.get("size",0)>cap:continue
   u=f["_links"]["stash:download"]["href"];a,b=get(urllib.parse.urljoin(base,u));a["manifest_file"]=f["path"];result.append(a)
   if b is not None:
    if len(b)!=f["size"] or hashlib.new(f["digestType"].lower().replace("-",""),b).hexdigest().lower()!=f["digest"].lower():a["stop"]="manifest mismatch";continue
    a["manifest_verified"]=True;save_data("symes_"+str(i),b,a)
 except Exception as e:result.append({"dryad_error":repr(e)})
 return result
def elsevier():
 result=[]
 pii="S0378112726008807"
 a,b=get("https://www.sciencedirect.com/science/article/pii/"+pii);result.append(a)
 urls=[]
 if b:
  txt=b.decode("utf8",errors="replace")
  urls=re.findall(r'https?://[^"\s<>]+mmc[12]\.[A-Za-z0-9]+',txt)
  urls=[u.replace("&amp;","&") for u in urls if urllib.parse.urlparse(u).hostname in ["ars.els-cdn.com","www.sciencedirect.com"]]
 candidates=[f"https://ars.els-cdn.com/content/image/1-s2.0-{pii}-mmc{i}.{ext}" for i in [1,2] for ext in ["xlsx","csv","docx","zip"]]
 urls=list(dict.fromkeys(urls+candidates))[:12]
 with concurrent.futures.ThreadPoolExecutor(max_workers=4) as e:
  ans=list(e.map(get,urls))
 for i,(a,b) in enumerate(ans):
  result.append(a)
  if b:save_data("cistrone_"+str(i),b,a)
 return result
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as e:
 f=[e.submit(dryad),e.submit(elsevier)]
 for x in f:receipt.extend(x.result())
(O/"receipt.json").write_text(json.dumps(receipt,default=str,indent=2))
print("RECEIPT="+json.dumps(receipt,default=str),flush=True)

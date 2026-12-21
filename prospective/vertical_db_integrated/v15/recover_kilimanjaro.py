"""Recover original figshare files, inventory tables, and freeze receipt. No speculative promotion."""
import csv,hashlib,json,pathlib,sys,urllib.request,zipfile,io
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
def get(url):
 req=urllib.request.Request(url,headers={'User-Agent':'batter-public-research-data/1.0','Accept':'*/*'})
 with urllib.request.urlopen(req,timeout=75) as response:return response.read()
meta=json.loads(get('https://api.figshare.com/v2/articles/14958312'))
assert meta['id']==14958312
(out/'metadata.json').write_text(json.dumps(meta,indent=2))
inventory=[]
for f in meta['files']:
 if f['size']>150_000_000:raise ValueError('source file too large to inspect')
 url=f.get('downloadUrl') or f.get('download_url') or f"https://api.figshare.com/v2/file/download/{f['id']}"
 print('file',f.get('name'),f.get('id'),sorted(f),url,flush=True)
 data=get(url);assert len(data)==f['size']
 digest=hashlib.sha256(data).hexdigest()
 if f.get('computed_md5'):assert hashlib.md5(data).hexdigest()==f['computed_md5']
 name=pathlib.Path(f['name']).name;(out/name).write_bytes(data)
 entries=[]
 if zipfile.is_zipfile(io.BytesIO(data)):
  with zipfile.ZipFile(io.BytesIO(data)) as z:
   entries=[dict(name=x.filename,bytes=x.file_size) for x in z.infolist()]
 inventory.append(dict(name=name,bytes=len(data),sha256=digest,url=url,entries=entries))
(out/'inventory.json').write_text(json.dumps(inventory,indent=2))
print(json.dumps(inventory,indent=2))

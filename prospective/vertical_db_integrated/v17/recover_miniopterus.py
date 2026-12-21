"""Recover original raw data, preserve byte hashes and metadata; do not equate metacarpal ratio with full digit ratio."""
import hashlib,json,pathlib,sys,urllib.request,urllib.parse
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
def get(url):
    req=urllib.request.Request(url,headers={'User-Agent':'Batter research data reuse'})
    with urllib.request.urlopen(req,timeout=120) as f:return f.read()
url='https://zenodo.org/api/records/17613323'
raw=get(url);(out/'record.json').write_bytes(raw);rec=json.loads(raw)
assert str(rec['id'])=='17613323'
files=[]
for x in rec['files']:
    name=x['key'];assert pathlib.Path(name).name==name
    b=get(x['links']['self']);assert len(b)==x['size']
    alg,digest=x['checksum'].split(':');assert hashlib.new(alg,b).hexdigest()==digest
    (out/name).write_bytes(b);files.append(dict(name=name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),checksum=x['checksum']))
(out/'manifest.json').write_text(json.dumps(dict(doi='10.5281/zenodo.17613323',files=files,scope='published raw morphology of 206 adult Miniopterus; D3M/D5M metacarpal proxy only; no full D5 reported'),indent=2)+'\n')
print(json.dumps(files,indent=2))

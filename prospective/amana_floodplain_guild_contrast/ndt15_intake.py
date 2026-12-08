from pathlib import Path
import requests,json,hashlib,concurrent.futures
O=Path('ndt15');O.mkdir(exist_ok=True);CAP=25_000_000
def get(url):
 with requests.get(url,timeout=25,stream=True,headers={'User-Agent':'Academic public data source verification','Accept':'*/*'}) as r:
  r.raise_for_status();b=bytearray()
  for c in r.iter_content(65536):
   b.extend(c)
   if len(b)>CAP:raise ValueError('size limit')
  return bytes(b)
def pdf(tag,url):
 try:
  b=get(url)
  assert b.startswith(b'%PDF')
  (O/(tag+'.pdf')).write_bytes(b)
  return {'source':tag,'status':'PDF recovered','bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
 except Exception as e:return {'source':tag,'status':'stop','error':str(e)[:250]}
def zenodo():
 try:
  j=json.loads(get('https://zenodo.org/api/records/4019867'))
  (O/'zenodo_manifest.json').write_text(json.dumps(j,indent=2))
  out=[]
  for f in j['files']:
   n=f['key'];assert Path(n).name==n
   if f['size']>CAP or not n.lower().endswith(('.csv','.tsv','.txt','.r','.rdata','.rds','.zip','.xlsx')):continue
   try:
    b=get(f['links']['self']);a,d=f['checksum'].split(':',1)
    assert len(b)==f['size'] and hashlib.new(a,b).hexdigest()==d
    (O/('nouragues_'+n)).write_bytes(b)
    out.append({'name':n,'sha256':hashlib.sha256(b).hexdigest(),'status':'verified'})
   except Exception as e:out.append({'name':n,'status':'stop','error':str(e)[:250]})
  return {'source':'Nouragues','status':'manifest verified','files':out}
 except Exception as e:return {'source':'Nouragues','status':'stop','error':str(e)[:250]}
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as e:
 fs=[e.submit(pdf,'Bonaccorso','https://flmnhbulletin.com/index.php/flmnh/article/download/flmnh-vol24-no4/vol24-no4'),e.submit(pdf,'Delaval','https://www.persee.fr/doc/revec_0249-7395_2005_num_60_2_1253.pdf'),e.submit(zenodo)]
 a=[f.result() for f in fs]
(O/'receipt.json').write_text(json.dumps(a,indent=2));print(json.dumps(a),flush=True)

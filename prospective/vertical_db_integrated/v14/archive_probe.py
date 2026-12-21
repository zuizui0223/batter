import urllib.request as u, json,csv,concurrent.futures,pathlib,zipfile,io,hashlib
import sys
p=pathlib.Path(sys.argv[2]);p.mkdir(exist_ok=True,parents=True)
rows=list(csv.DictReader(open(sys.argv[1])))
def f(x):
 k=x['dataset_key']
 try:
  ep=json.load(u.urlopen('https://api.gbif.org/v1/dataset/'+k+'/endpoint',timeout=30));url=next(y['url'] for y in ep if y['type']=='DWC_ARCHIVE')
  z=u.urlopen(url,timeout=60).read();f=zipfile.ZipFile(io.BytesIO(z));(p/(k+'.zip')).write_bytes(z)
  files=[]
  for n in f.namelist():
   if n.endswith('.txt') or n.endswith('.csv'):
    with f.open(n) as s: header=s.readline().decode('utf-8-sig',errors='replace').strip()
    files.append([n,header[:3000]])
  return dict(key=k,title=x['title'],doi=x['doi'],url=url,sha256=hashlib.sha256(z).hexdigest(),size=len(z),files=files,status='retrieved')
 except Exception as e:return dict(key=k,title=x['title'],doi=x['doi'],status='failed',error=str(e))
with concurrent.futures.ThreadPoolExecutor(5) as ex:
 out=[]
 for a in ex.map(f,rows):
  out.append(a);print(a['title'],a['status'],str(a.get('files',a.get('error')))[:160],flush=True)
(p/'probe.json').write_text(json.dumps(out,indent=2))

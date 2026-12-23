import urllib.request,urllib.parse,concurrent.futures,hashlib,pathlib,json,zipfile,tarfile,io,re,xml.etree.ElementTree as ET
from openpyxl import load_workbook
from pypdf import PdfReader
out=pathlib.Path('retrieved25');out.mkdir(exist_ok=True)
def fetch(url,timeout=45):
 req=urllib.request.Request(url,headers={'User-Agent':'Research data acquisition (Python urllib)','Accept':'*/*'})
 with urllib.request.urlopen(req,timeout=timeout) as r:
  b=r.read(90_000_001)
  if len(b)>90_000_000:raise ValueError('size limit')
  if b.lstrip().lower().startswith((b'<!doctype html',b'<html')):raise ValueError('HTML response, not data')
  return b
def save(label,b,url):
 p=out/label;p.write_bytes(b);return {'file':label,'url':url,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
def inspect_zip(label,b):
 if not b.startswith(b'PK'):return []
 z=zipfile.ZipFile(io.BytesIO(b));res=[]
 for i,n in enumerate(z.namelist()):
  if n.lower().endswith(('.csv','.tsv','.xlsx','.txt','.md','.r','.rmd','.docx')) and not n.endswith('/'):
   data=z.read(n);name=label+'_'+pathlib.Path(n).name
   if len(data)>60_000_000:continue
   res.append(save(name,data,label+'#'+n))
 return res
def dryad():
 rr=[]
 urls=['https://datadryad.org/api/v2/versions/286547/files','https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.0vt4b8h2d/versions']
 for u in urls:
  try:
   b=fetch(u);data=json.loads(b);rr.append(save('dryad_'+str(len(rr))+'.json',b,u))
   for f in data.get('_embedded',{}).get('stash:files',[]):
    path=f.get('path',''); link=f.get('_links',{}).get('stash:download',{}).get('href')
    if link and path:
     url=urllib.parse.urljoin(u,link)
     try:rr.append(save('dryad_'+pathlib.Path(path).name,fetch(url),url))
     except Exception as e:rr.append({'url':url,'error':str(e)})
  except Exception as e:rr.append({'url':u,'error':str(e)})
 for u in ['https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.0vt4b8h2d/download','https://datadryad.org/api/v2/versions/286547/download']:
  try:
   b=fetch(u);assert b.startswith(b'PK');rr.append(save('dryad_full.zip',b,u));rr+=inspect_zip('dryad_full',b);break
  except Exception as e:rr.append({'url':u,'error':str(e)})
 return rr
def zenodo():
 rr=[]
 for id in ['6661542','6661541']:
  u='https://zenodo.org/api/records/'+id
  try:
   b=fetch(u);data=json.loads(b);rr.append(save('zenodo_'+id+'.json',b,u))
   for f in data.get('files',[]):
    url=f.get('links',{}).get('self') or f.get('links',{}).get('download')
    key=f['key']
    if int(f.get('size',0))>80_000_000:continue
    try:
     bb=fetch(url);rr.append(save('zenodo_'+id+'_'+pathlib.Path(key).name,bb,url));rr+=inspect_zip('zenodo_'+id,bb) if key.lower().endswith('.zip') else []
    except Exception as e:rr.append({'url':url,'error':str(e)})
  except Exception as e:rr.append({'url':u,'error':str(e)})
 return rr
def cevennes():
 rr=[]
 # NCBI open-access official package metadata, then archive.
 u='https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id=PMC8134465'
 try:
  b=fetch(u);rr.append(save('cevennes_oa.xml',b,u));root=ET.fromstring(b)
  for lk in root.findall('.//link'):
   href=lk.get('href','')
   if lk.get('format')!='tgz':continue
   url=href.replace('ftp://','https://',1)
   try:
    bb=fetch(url);rr.append(save('cevennes_oa.tgz',bb,url))
    with tarfile.open(fileobj=io.BytesIO(bb)) as t:
     for m in t.getmembers():
      if m.isfile() and m.name.lower().endswith(('.xlsx','.docx','.xml','.nxml','.csv')):
       rr.append(save('cevennes_'+pathlib.Path(m.name).name,t.extractfile(m).read(),url+'#'+m.name))
   except Exception as e:rr.append({'url':url,'error':str(e)})
 except Exception as e:rr.append({'url':u,'error':str(e)})
 # Direct publisher supplements and Europe PMC as alternate public routes.
 for i in [1,2]:
  name=f'41598_2021_89660_MOESM{i}_ESM.xlsx'
  if (out/('cevennes_'+name)).exists():continue
  for url in [f'https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41598-021-89660-z/MediaObjects/{name}',f'https://pmc.ncbi.nlm.nih.gov/articles/instance/8134465/bin/{name}',f'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8134465/supplementaryFiles']:
   try:
    bb=fetch(url);assert bb.startswith(b'PK')
    if 'supplementaryFiles' in url:rr.append(save('cevennes_epmc.zip',bb,url));rr+=inspect_zip('cevennes',bb)
    else:rr.append(save('cevennes_'+name,bb,url))
    break
   except Exception as e:rr.append({'url':url,'error':str(e)})
 return rr
def limousin():
 rr=[]
 for u in ['https://www.plume-de-naturalistes.fr/wp-content/uploads/2021/02/01_BARATAUDGIOSA_2021-01_Activite-chiropteres_sol-canopee_Plume5_1-38.pdf','https://gmhl.asso.fr/wp-content/uploads/2023/06/GMHL_2020_Stratification-verticale-activite-chiropteres-forestiers.pdf']:
  try:
   bb=fetch(u);assert bb.startswith(b'%PDF');p='limousin_'+str(len(rr));rr.append(save(p+'.pdf',bb,u))
   txt='\n'.join('PAGE '+str(i+1)+'\n'+(pg.extract_text() or '') for i,pg in enumerate(PdfReader(io.BytesIO(bb)).pages))
   rr.append(save(p+'.txt',txt.encode(),u+'#text'))
  except Exception as e:rr.append({'url':u,'error':str(e)})
 return rr
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
 results=dict(zip(['dryad','zenodo','cevennes','limousin'],pool.map(lambda fn:fn(),[dryad,zenodo,cevennes,limousin])))
for p in out.glob('*.xlsx'):
 try:
  w=load_workbook(p,read_only=True,data_only=True)
  results.setdefault('workbooks',[]).append({'file':p.name,'sheets':[{'sheet':s.title,'rows':s.max_row,'cols':s.max_column,'preview':list(s.values)[:4]} for s in w]})
 except Exception as e:results.setdefault('workbooks',[]).append({'file':p.name,'error':str(e)})
(out/'receipt.json').write_text(json.dumps(results,default=str,indent=2));print(json.dumps(results,default=str,indent=2))

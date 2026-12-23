"""Retrieve source-native public data; do not promote until schema/effort/site review."""
import concurrent.futures,hashlib,io,json,pathlib,urllib.request,zipfile,csv,re
from openpyxl import load_workbook
from pypdf import PdfReader
out=pathlib.Path('retrieved');out.mkdir(exist_ok=True)
sources={
'cevennes1':['https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41598-021-89660-z/MediaObjects/41598_2021_89660_MOESM1_ESM.xlsx','https://pmc.ncbi.nlm.nih.gov/articles/instance/8134465/bin/41598_2021_89660_MOESM1_ESM.xlsx'],
'cevennes2':['https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41598-021-89660-z/MediaObjects/41598_2021_89660_MOESM2_ESM.xlsx','https://pmc.ncbi.nlm.nih.gov/articles/instance/8134465/bin/41598_2021_89660_MOESM2_ESM.xlsx'],
'cevennes_europepmc':['https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8134465/supplementaryFiles'],
'philippines':['https://cloud.gbif.org/asia/archive.do?r=fruitbatsofedc'],
'guadeloupe':['https://www.plume-de-naturalistes.fr/wp-content/uploads/2025/01/03_GERVAINJOURDAN_2025-01_Chiropteres-entomofaune-canopee-sous-bois-tropical_Plume9_105-198.pdf'],
'limousin':['https://gmhl.asso.fr/wp-content/uploads/2023/06/GMHL_2020_Stratification-verticale-activite-chiropteres-forestiers.pdf'],
'bdffp_dryad':['https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.0vt4b8h2d'],
}
def get(url):
 req=urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0 research data retrieval'})
 with urllib.request.urlopen(req,timeout=50) as r:
  b=r.read(60*1024*1024+1)
  if len(b)>60*1024*1024:raise ValueError('file too large for intake')
  return b
def summarize_xlsx(b,label):
 wb=load_workbook(io.BytesIO(b),data_only=True,read_only=True)
 result=[]
 for i,s in enumerate(wb):
  rows=[list(r) for r in s.values]
  nonempty=[r for r in rows if any(x is not None for x in r)]
  result.append(dict(sheet=s.title,rows=len(rows),cols=s.max_column,preview=nonempty[:4]))
  with (out/f'{label}_sheet{i}.csv').open('w',newline='') as f:csv.writer(f).writerows(rows)
 return result
def one(item):
 label,urls=item;errors=[]
 for url in urls:
  try:
   b=get(url)
   if b.startswith(b'PK'):
    (out/f'{label}.zip').write_bytes(b)
    z=zipfile.ZipFile(io.BytesIO(b)); names=z.namelist()
    if '[Content_Types].xml' in names:
     return dict(source=label,url=url,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),sheets=summarize_xlsx(b,label))
    d=dict(source=label,url=url,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),members=names)
    for i,n in enumerate(names):
     if n.lower().endswith('.xlsx'):d[f'workbook_{i}']=summarize_xlsx(z.read(n),label+f'_{i}')
     elif n.lower().endswith(('.txt','.csv','.tsv')):
      data=z.read(n).decode('utf-8-sig',errors='replace')
      d[f'preview_{i}']=data.splitlines()[:4]
      (out/f'{label}_{i}.txt').write_text(data)
    return d
   if b.startswith(b'%PDF'):
    (out/f'{label}.pdf').write_bytes(b); reader=PdfReader(io.BytesIO(b))
    pages=[p.extract_text() or '' for p in reader.pages]
    (out/f'{label}.txt').write_text('\n\n'.join(f'PAGE {i+1}\n{p}' for i,p in enumerate(pages)))
    return dict(source=label,url=url,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),pages=len(pages))
   if label=='bdffp_dryad':
    j=json.loads(b);(out/f'{label}.json').write_text(json.dumps(j,indent=2)); return dict(source=label,url=url,bytes=len(b),links=j.get('_links'))
   raise ValueError('unexpected format '+str(b[:80]))
  except Exception as e:errors.append(str(e))
 return dict(source=label,status='failed',errors=errors)
with concurrent.futures.ThreadPoolExecutor(max_workers=7) as pool:result=list(pool.map(one,sources.items()))
(out/'retrieval.json').write_text(json.dumps(result,indent=2,default=str))
print(json.dumps(result,default=str))

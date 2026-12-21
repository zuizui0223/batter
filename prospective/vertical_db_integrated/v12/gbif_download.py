"""Request a DOI-bearing GBIF archive. No credentials written to disk or logs."""
import base64,json,os,pathlib,re,sys,time,urllib.error,urllib.request,urllib.parse
api='https://api.gbif.org/v1/occurrence/'
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
def request(url,data=None,headers=None):
    req=urllib.request.Request(url,data=data,headers={'User-Agent':'Batter research data integration v12',**(headers or {})})
    with urllib.request.urlopen(req,timeout=180) as r:return r.read()
def eq(k,v):return dict(type='equals',key=k,value=v)
predicate=dict(type='and',predicates=[eq('TAXON_KEY','734'),eq('HAS_COORDINATE','true'),eq('HAS_GEOSPATIAL_ISSUE','false'),eq('OCCURRENCE_STATUS','PRESENT'),dict(type='in',key='CONTINENT',values=['AFRICA','ASIA'])])
key=(os.environ.get('GBIF_DOWNLOAD_KEY') or '').strip()
if not key and (out/'download_key.txt').exists():key=(out/'download_key.txt').read_text().strip()
if not key:
    user=os.environ.get('GBIF_USER') or os.environ.get('GBIF_USERNAME')
    password=os.environ.get('GBIF_PASSWORD') or os.environ.get('GBIF_PWD')
    if not user or not password:raise SystemExit('GBIF username/password secrets unavailable; no download submitted')
    auth=base64.b64encode(f'{user}:{password}'.encode()).decode()
    body=dict(creator=user,sendNotification=False,format='SIMPLE_CSV',predicate=predicate)
    try:key=request(api+'download/request',json.dumps(body).encode(),{'Content-Type':'application/json','Authorization':'Basic '+auth}).decode().strip()
    except urllib.error.HTTPError as e:raise SystemExit(f'GBIF submission HTTP {e.code}; check predicate and credentials') from None
assert re.fullmatch(r'\d+-\d+',key), 'invalid download key'
(out/'download_key.txt').write_text(key+'\n');print('GBIF download key:',key,flush=True)
for i in range(90):
    try:meta=json.loads(request(api+'download/'+key))
    except (urllib.error.URLError,TimeoutError):time.sleep(30);continue
    status=meta['status'];print('GBIF status:',status,flush=True)
    # Preserve public provenance, not account identifiers or email.
    receipt={k:meta.get(k) for k in ['key','doi','status','created','modified','totalRecords','size','downloadLink']}
    receipt['predicate']=meta.get('request',{}).get('predicate')
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    if status=='SUCCEEDED':break
    if status in ('FAILED','KILLED','CANCELLED','FILE_ERASED'):raise SystemExit('GBIF terminal '+status)
    time.sleep(30)
else:raise SystemExit('GBIF still pending after polling budget; resume with recorded key')
assert meta.get('doi') and meta.get('downloadLink')
# Reuse is permitted only for the exact scope of this workflow.
def canon(p):
    if 'predicates' in p:return (p['type'].lower(),tuple(sorted(map(canon,p['predicates']))))
    return (p['type'].lower(),p['key'],str(p.get('value','')).lower(),tuple(sorted(p.get('values',[]))))
assert canon(receipt['predicate'])==canon(predicate), 'download predicate differs from v12 scope'
with urllib.request.urlopen(meta['downloadLink'],timeout=300) as r, (out/'occurrence.zip').open('wb') as f:
    import shutil
    shutil.copyfileobj(r,f)

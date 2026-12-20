"""Acquire public metadata for frozen 660-record bibliography; no eligibility from text alone."""
import base64,csv,gzip,hashlib,html,json,re,sqlite3,time,urllib.request,urllib.parse,urllib.error,os
from pathlib import Path
from collections import defaultdict,Counter
p=Path(__file__).parent
m=json.loads((p/'delta_manifest.json').read_text())
g=base64.b64decode(''.join((p/f'delta_{i:02}.b64').read_text() for i in range(m['parts'])),validate=True)
assert hashlib.sha256(g).hexdigest()==m['gzip_sha256']
c=sqlite3.connect(':memory:');c.row_factory=sqlite3.Row;c.executescript(gzip.decompress(g).decode())
rows=[dict(r) for r in c.execute('select * from exp_candidate_screen order by row_index')]
assert len(rows)==660 and len({r['record_id'] for r in rows})==660
out=Path(os.environ.get('SCREEN_OUT','abstract_screen_result'));out.mkdir(exist_ok=True)
log=[];oa={};ep={};dc={};cr={}
def get(url,params,tag):
 full=url+'?'+urllib.parse.urlencode(params) if params else url
 for attempt in range(2):
  try:
   req=urllib.request.Request(full,headers={'Accept':'application/json','User-Agent':'BatVerticalDB source audit (https://github.com/zuizui0223/batter)'})
   with urllib.request.urlopen(req,timeout=25) as f:raw=f.read()
   log.append(dict(tag=tag,url=full,sha256=hashlib.sha256(raw).hexdigest(),status='ok'));return json.loads(raw)
  except Exception as e:
   log.append(dict(tag=tag,url=full,attempt=attempt,status='error',error=str(e)[:200]))
   if isinstance(e,urllib.error.HTTPError) and e.code not in (429,500,502,503,504):break
   if attempt==0:time.sleep(5)
 return None
def batches(x,n):
 for i in range(0,len(x),n):yield x[i:i+n]
def clean(s):return re.sub(r'\s+',' ',html.unescape(re.sub(r'<[^>]+>',' ',s or ''))).strip()
def doi(s):return re.sub(r'^https?://(?:dx\.)?doi\.org/','',s or '').lower()
def unindex(x):
 if not x:return ''
 tokens={i:k for k,v in x.items() for i in v}
 return ' '.join(tokens.get(i,'[gap]') for i in range(max(tokens)+1)) if tokens else ''
ids=sorted({v.split('/')[-1] for r in rows for v in r['native_ids'].split(';') if v.startswith('OpenAlex:')})
for batch in batches(ids,25):
 j=get('https://api.openalex.org/works',{'filter':'openalex_id:'+'|'.join(batch),'per_page':len(batch),'select':'id,doi,title,abstract_inverted_index,publication_year'},'openalex')
 if j:
  for a in j.get('results',[]):
   k=a['id'].split('/')[-1]
   if k in batch:oa[k]={'title':a.get('title'),'doi':doi(a.get('doi')),'abstract':unindex(a.get('abstract_inverted_index'))}
 time.sleep(1)
# Exact DOI join for EPMC; direct source IDs where DOI absent.
ds=sorted({r['doi'] for r in rows if r['doi']})
for batch in batches(ds,18):
 q=' OR '.join('DOI:"'+d.replace('"','')+'"' for d in batch)
 j=get('https://www.ebi.ac.uk/europepmc/webservices/rest/search',{'query':q,'resultType':'core','format':'json','pageSize':100},'europepmc_doi')
 if j:
  for a in j.get('resultList',{}).get('result',[]):
   d=doi(a.get('doi'))
   if d in batch and (d not in ep or bool(a.get('abstractText')) and not ep[d]['abstract']):
    ep[d]={'title':a.get('title'),'abstract':clean(a.get('abstractText')),'source':a.get('source'),'id':a.get('id')}
 time.sleep(.3)
for sourceid in sorted({v.removeprefix('EuropePMC:') for r in rows if not r['doi'] for v in r['native_ids'].split(';') if v.startswith('EuropePMC:')}):
 source,i=sourceid.split(':',1)
 j=get('https://www.ebi.ac.uk/europepmc/webservices/rest/search',{'query':f'EXT_ID:{i} AND SRC:{source}','resultType':'core','format':'json'},'europepmc_id')
 if j:
  for a in j.get('resultList',{}).get('result',[]):
   if a.get('id')==i and a.get('source')==source:ep[sourceid]={'title':a.get('title'),'abstract':clean(a.get('abstractText')),'source':source,'id':i}
# DataCite metadata descriptions are not assumed to be article abstracts.
dids=sorted({v.removeprefix('DataCite:') for r in rows for v in r['native_ids'].split(';') if v.startswith('DataCite:')})
for batch in batches(dids,15):
 q=' OR '.join('doi:"'+d.replace('"','')+'"' for d in batch)
 j=get('https://api.datacite.org/dois',{'query':q,'page[size]':100},'datacite')
 if j:
  for a in j.get('data',[]):
   k=a.get('id','').lower()
   if k not in batch:continue
   x=a['attributes'];desc=x.get('descriptions') or []
   dc[k]={'title':(x.get('titles') or [{}])[0].get('title'),'abstract':clean(' '.join(v.get('description','') for v in desc if v.get('descriptionType')=='Abstract')),'other_description':clean(' '.join(v.get('description','') for v in desc if v.get('descriptionType')!='Abstract'))}
 time.sleep(.3)
# exact DOI crossref fallback, prioritised, bounded at 120 missing abstracts
def available(r):
 return bool(ep.get(r['doi'],{}).get('abstract') or any(oa.get(v.split('/')[-1],{}).get('abstract') or dc.get(v.removeprefix('DataCite:').lower(),{}).get('abstract') or ep.get(v.removeprefix('EuropePMC:'),{}).get('abstract') for v in r['native_ids'].split(';')))
missing=sorted((r for r in rows if r['doi'] and not available(r)),key=lambda r:(not r['africa_asia_title_hint'],r['title_stage'] not in ('priority_source_review','vertical_candidate'),r['row_index']))
for r in missing[:120]:
 d=r['doi'];j=get('https://api.crossref.org/works/'+urllib.parse.quote(d,safe='/'),{},'crossref')
 if j:
  x=j.get('message',{})
  if doi(x.get('DOI'))==d:cr[d]={'title':(x.get('title') or [''])[0],'abstract':clean(x.get('abstract'))}
 time.sleep(.2)
bat=re.compile(r'\b(bats?|chiropter\w*|pteropod\w*|phyllostom\w*|morceg\w*|murci[eé]lag\w*|flying fox\w*)\b|コウモリ|蝙蝠|翼手',re.I)
height=re.compile(r'vertical|stratifi|strat[au]|canopy|understor|understore|midstor|flight height|above ground|dossel|dosel|垂直|鉛直',re.I)
forest=re.compile(r'forest|woodland|rainforest|dossel|bosque|森林|林冠',re.I)
proxy=re.compile(r'stable isotope|isotopic|wind turbine|wind mast|wind farm|roost|pollination|seed dispers',re.I)
results=[]
for r in rows:
 options=[]
 for v in r['native_ids'].split(';'):
  if v.startswith('OpenAlex:'):options.append(('OpenAlex',oa.get(v.split('/')[-1],{}).get('abstract','')))
  elif v.startswith('DataCite:'):options.append(('DataCite',dc.get(v.removeprefix('DataCite:').lower(),{}).get('abstract','')))
  elif v.startswith('EuropePMC:'):options.append(('EuropePMC',ep.get(v.removeprefix('EuropePMC:'),{}).get('abstract','')))
 options += [('EuropePMC',ep.get(r['doi'],{}).get('abstract','')),('Crossref',cr.get(r['doi'],{}).get('abstract',''))]
 options=[(k,v) for k,v in options if v]
 src,a=max(options,key=lambda t:len(t[1])) if options else ('','')
 t=r['title']+' '+a
 if not a:status='abstract_unavailable'
 elif bat.search(t) and height.search(t) and forest.search(t):status='forest_height_candidate_read_original'
 elif bat.search(t) and height.search(t):status='height_other_habitat_or_context'
 elif bat.search(t):status='bat_metadata_no_explicit_height'
 else:status='other_or_ambiguous'
 results.append(dict(record_id=r['record_id'],row_index=r['row_index'],doi=r['doi'],title=r['title'],title_stage=r['title_stage'],africa_asia_title_hint=r['africa_asia_title_hint'],abstract_source=src,abstract=a,abstract_stage=status,proxy_or_nonforest_keyword=bool(proxy.search(t)),formal_admission='not_evaluated'))
with (out/'abstract_screen.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(results[0]));w.writeheader();w.writerows(results)
(out/'metadata.json').write_text(json.dumps(dict(openalex=oa,europepmc=ep,datacite=dc,crossref=cr),ensure_ascii=False))
(out/'request_log.json').write_text(json.dumps(log,ensure_ascii=False,indent=2))
summary={'records':len(results),'abstracts':sum(bool(r['abstract']) for r in results),'regional_abstracts':sum(bool(r['abstract']) and r['africa_asia_title_hint'] for r in results),'stages':dict(Counter(r['abstract_stage'] for r in results)),'requests':dict(Counter(x['status'] for x in log)),'fulltext_admission_count':None,'crossref_fallback_cap':120}
(out/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary),flush=True)

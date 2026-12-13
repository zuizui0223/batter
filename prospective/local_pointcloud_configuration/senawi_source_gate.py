"""Bounded public-source discovery. No performance response scoring."""
from pathlib import Path
import requests, hashlib, json, re, urllib.parse
from bs4 import BeautifulSoup
OUT=Path('senawi_source_output');OUT.mkdir(exist_ok=True)
R={'status':'START','doi':'10.1242/jeb.203950','requests':[],'candidate_items':[],'public_files':[],'limits':['No access bypass. Source discovery only. No species-performance scores inferred.']}
S=requests.Session();S.headers.update({'User-Agent':'Academic research source verification (public metadata)','Accept':'*/*'})
def save():
    (OUT/'receipt.json').write_text(json.dumps(R,indent=2,allow_nan=False)+'\n')
    print('SENAWI_GATE '+json.dumps(R,allow_nan=False),flush=True)
def get(u,params=None,cap=15_000_000,post=None):
    rec={'url':u,'params':params};R['requests'].append(rec)
    try:
        with (S.post(u,json=post,timeout=(12,25),stream=True) if post is not None else S.get(u,params=params,timeout=(12,25),stream=True)) as r:
            rec.update(http=r.status_code,final_url=r.url.split('?')[0],content_type=r.headers.get('Content-Type'))
            if r.status_code!=200:return None
            b=bytearray()
            for x in r.iter_content(65536):
                b.extend(x)
                if len(b)>cap:raise ValueError('byte cap')
            b=bytes(b);rec.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
            return b
    except Exception as e:rec['error']=type(e).__name__+': '+str(e)[:150];return None
def js(u,params=None,post=None):
    b=get(u,params,cap=8_000_000,post=post)
    if b is None:return {}
    try:return json.loads(b)
    except Exception:return {}
def pdf(u,label):
    if not isinstance(u,str) or not u.startswith('https://'):return
    b=get(u,cap=30_000_000)
    if b and b.startswith(b'%PDF-'):
        name=re.sub('[^a-zA-Z0-9_-]','_',label)+'.pdf'
        (OUT/name).write_bytes(b)
        R['public_files'].append({'file':name,'source':u,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'kind':'pdf_needs_page_review'})
def vals(m,k):
    return [str(v.get('value','')) for v in m.get(k,[]) if isinstance(v,dict)]
# Metadata publishers and public alternatives.
m=js('https://api.crossref.org/works/10.1242/jeb.203950').get('message',{})
R['crossref']={k:m.get(k) for k in ['title','DOI','URL','link','relation'] if k in m}
o=js('https://api.openalex.org/works/https://doi.org/10.1242/jeb.203950')
R['openalex']={'id':o.get('id'),'open_access':o.get('open_access'),'locations':[{k:x.get(k) for k in ['landing_page_url','pdf_url','is_oa','version']} for x in o.get('locations',[])]}
urls=[]
for x in o.get('locations',[]):
    if x.get('is_oa') and x.get('pdf_url'):urls.append(x['pdf_url'])
for x in m.get('link',[]):
    if x.get('content-type')=='application/pdf' and x.get('URL'):urls.append(x['URL'])
for i,u in enumerate(dict.fromkeys(urls)):
    if i>=3:break
    pdf(u.replace('http://','https://',1),'article_'+str(i))
# Search Figshare and DataCite public metadata.
f=js('https://api.figshare.com/v2/articles/search',post={'search_for':'Clutter negotiating ability in an ensemble of forest interior bats','limit':20})
R['figshare']=[{k:x.get(k) for k in ['id','title','doi','url_public_html']} for x in f] if isinstance(f,list) else []
d=js('https://api.datacite.org/dois',{'query':'titles.title:"Clutter negotiating ability" OR titles.title:"The Relationship between Morphology and Ecological Performance in Malaysian Insectivorous Bats"','page[size]':25})
R['datacite']=[{'doi':x.get('id'),'titles':x.get('attributes',{}).get('titles'),'url':x.get('attributes',{}).get('url')} for x in d.get('data',[])]
# Exact institutional dissertation search, anonymous DSpace REST only.
base='https://ttu-ir.tdl.org/server/api'
for query in ['"The Relationship between Morphology and Ecological Performance in Malaysian Insectivorous Bats"','"Senawi, Juliana"','"Juliana Senawi"']:
    x=js(base+'/discover/search/objects',{'query':query,'size':20})
    entries=x.get('_embedded',{}).get('searchResult',{}).get('_embedded',{}).get('objects',[])
    R.setdefault('dspace_counts',[]).append({'query':query,'objects':len(entries)})
    for e in entries:
        item=e.get('_embedded',{}).get('indexableObject',{})
        md=item.get('metadata',{})
        title=' '.join(vals(md,'dc.title')) or item.get('name','')
        author=vals(md,'dc.contributor.author')
        if 'morphology and ecological performance in malaysian insectivorous bats' not in title.lower():continue
        uid=item.get('uuid') or item.get('id')
        if not uid or any(z.get('uuid')==uid for z in R['candidate_items']):continue
        rec={'title':title,'authors':author,'uuid':uid,'handle':item.get('handle'),'access':vals(md,'dc.rights.accessRights'),'bundles':[]}
        R['candidate_items'].append(rec)
        if not any('senawi' in a.lower() for a in author):continue
        b=js(base+'/core/items/'+uid+'/bundles',{'size':20})
        for bundle in b.get('_embedded',{}).get('bundles',[]):
            if bundle.get('name')!='ORIGINAL':continue
            bid=bundle.get('uuid')
            v=js(base+'/core/bundles/'+bid+'/bitstreams',{'size':20})
            for file in v.get('_embedded',{}).get('bitstreams',[]):
                info={k:file.get(k) for k in ['uuid','name','sizeBytes','checkSum']}
                rec['bundles'].append(info)
                if str(file.get('name','')).lower().endswith('.pdf') and 0<int(file.get('sizeBytes',0))<=30_000_000:
                    u=file.get('_links',{}).get('content',{}).get('href')
                    if isinstance(u,str) and u.startswith('https://ttu-ir.tdl.org/'):pdf(u,'thesis_'+str(file.get('uuid')))
    if R['candidate_items']:break
# No scores extracted; explicitly record whether reviewable bytes were found.
R['status']='PUBLIC_DOCUMENT_REVIEW_REQUIRED' if R['public_files'] else 'NO_PUBLIC_DOCUMENT_BYTES_ADMITTED'
save()

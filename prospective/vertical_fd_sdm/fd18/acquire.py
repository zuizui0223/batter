"""FD18 ordinary public source intake; never treats HTML or denied files as data."""
from pathlib import Path
import requests,hashlib,json,re,html
from urllib.parse import urljoin,urlparse
from html.parser import HTMLParser
p=Path('fd18_intake');p.mkdir(exist_ok=True)
s=requests.Session();s.headers.update({'User-Agent':'vertical-FD-research-source-audit/1.0 (academic reproducibility)','Accept-Encoding':'identity'})
R={'records':[],'errors':[],'metadata':{}}
def save(): (p/'receipt.json').write_text(json.dumps(R,indent=2))
def get(url,cap=12*1024*1024):
    if urlparse(url).scheme!='https':raise ValueError('HTTPS only')
    with s.get(url,timeout=(8,20),stream=True) as r:
        r.raise_for_status();b=bytearray()
        for c in r.iter_content(65536):
            b.extend(c)
            if len(b)>cap:raise ValueError('size cap')
        return bytes(b),r.url,r.headers.get('Content-Type','')
def record(name,b,u,ct,md5=None):
    if not b or b'<html' in b[:1024].lower() or b'<!doctype html' in b[:1024].lower():raise ValueError('empty or HTML')
    if name.endswith('.pdf') and not b.startswith(b'%PDF-'):raise ValueError('not PDF')
    if md5 and hashlib.md5(b).hexdigest()!=md5:raise ValueError('MD5 mismatch')
    (p/name).write_bytes(b)
    R['records'].append({'name':name,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'md5':hashlib.md5(b).hexdigest(),'expected_md5':md5,'content_type':ct,'source_url':u.split('?')[0]});save()
def err(name,e): R['errors'].append({'name':name,'error':str(e).split('?')[0][:300]});save()
class Links(HTMLParser):
    def __init__(self):super().__init__();self.links=[]
    def handle_starttag(self,t,a):
        a=dict(a)
        if t=='a' and 'href' in a:self.links.append(a['href'])
try:
    b,u,ct=get('https://reposit.haw-hamburg.de/handle/20.500.12738/19247.2?locale=en',3*1024*1024)
    a=Links();a.feed(b.decode(errors='replace'))
    links=[urljoin(u,x) for x in a.links if 'bitstream' in x.lower()]
    R['metadata']['haw']={'landing':u.split('?')[0],'links':[x.split('?')[0] for x in links]};save()
    for name in ['bat_activity_transects_EN.txt','analysis.R']:
        try:
            m=next(x for x in links if name.lower() in x.lower())
            b,u,c=get(m);record('haw__'+name,b,u,c)
        except Exception as e:err('haw:'+name,e)
except Exception as e:err('haw_landing',e)
try:
    b,u,c=get('https://zenodo.org/api/records/10149959',2*1024*1024);z=json.loads(b)
    fs=z.get('files',[]);R['metadata']['solar']={'title':z.get('metadata',{}).get('title'),'doi':z.get('doi'),'files':[{'key':f['key'],'size':f['size'],'checksum':f.get('checksum')} for f in fs]};save()
    f=next(f for f in fs if f['key']=='data_bats_barre et al 2023.csv')
    assert f['checksum']=='md5:60ce63b79fd8a5b9bc4771997de97839'
    b,u,c=get(f['links']['self'],8*1024*1024);assert len(b)==f['size'];record('solar.csv',b,u,c,f['checksum'].split(':')[1])
except Exception as e:err('solar',e)
for name,u in [('baker_supplement.pdf','https://www.publish.csiro.au/pc/acc/PC19045/PC19045_AC.pdf'),('why_bird_newsletter.pdf','https://www.ausbats.org.au/uploads/4/4/9/0/44908845/absn11.pdf')]:
    try:
        b,u,c=get(u,16*1024*1024);record(name,b,u,c)
    except Exception as e:err(name,e)
R['status']='INTAKE_ONLY' if R['records'] else 'SOURCE_ACCESS_STOP';save()
print(json.dumps(R,indent=2))

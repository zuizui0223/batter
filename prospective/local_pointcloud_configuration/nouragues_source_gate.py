"""Nouragues published source and nominal LAS/LAZ header bounds. No ecological fit."""
from pathlib import Path
import concurrent.futures as cf
import csv, hashlib, io, json, re, struct, urllib.parse, xml.etree.ElementTree as ET
import requests
from bs4 import BeautifulSoup
import pandas as pd
from shapely.geometry import Point,box
from shapely.ops import unary_union
from pyproj import Transformer
HERE=Path(__file__).resolve().parent
OUT=HERE/'nouragues_gate_output';OUT.mkdir(exist_ok=True)
BASE='https://dap.ceda.ac.uk/neodc/forestscan/data/french_guiana/nourages/ALS-Nouragues-2019-PerPlot/'
PATH=urllib.parse.urlsplit(BASE).path
r={'status':'SOURCE_SCREEN','sources':{},'limits':['Locality candidates, not exact red/green tower positions. Header bounds are not mapped return coverage. No actual point-cloud geometry or biological model.']}
def get(url,cap=10_000_000):
    with requests.get(url,stream=True,timeout=(20,45),headers={'User-Agent':'Academic source verification'}) as q:
        q.raise_for_status()
        b=bytearray()
        for c in q.iter_content(65536):
            b.extend(c)
            if len(b)>cap:raise ValueError('byte cap')
        return bytes(b)
def file_sha(b):return hashlib.sha256(b).hexdigest()
def record(id,wanted):
    meta=json.loads(get(f'https://zenodo.org/api/records/{id}',2_000_000))
    assert int(meta['id'])==id
    z={'title':meta['metadata']['title'],'doi':meta['metadata'].get('doi'),'files':[]}
    r['sources'][str(id)]=z
    for f in meta['files']:
        name=f['key']
        if name not in wanted:continue
        assert int(f['size'])<5_000_000
        b=get(f['links']['self'],5_000_000)
        alg,expected=f['checksum'].split(':')
        assert len(b)==int(f['size']) and hashlib.new(alg,b).hexdigest()==expected
        row={'file':name,'sha256':file_sha(b),'bytes':len(b)}
        if name.lower().endswith('.csv'):
            d=pd.read_csv(io.BytesIO(b),low_memory=False)
            row.update(rows=len(d),columns=list(d.columns),missing={str(k):int(v) for k,v in d.isna().sum().items()},small_cardinality={str(c):sorted(map(str,d[c].dropna().unique())) for c in d.columns if 0<d[c].nunique()<=8})
        else:
            txt=b.decode('utf-8-sig',errors='replace')
            row['coordinate_effort_mentions']=[line[:500] for line in txt.splitlines() if re.search(r'coord|latitude|longitude|tower|height|effort|hour|detector|microphone|time zone|timezone',line,re.I)][:50]
        z['files'].append(row)
    assert {x['file'] for x in z['files']}==set(wanted)
    z['status']='VERIFIED_SOURCE'
for id,wanted in [(4265167,{'Bats.csv'}),(13883739,{'FrenchGuianaBatIDs.csv','README.txt'})]:
    try:record(id,wanted)
    except Exception as e:r['sources'].setdefault(str(id),{}).update(status='SOURCE_OR_SCHEMA_STOP',error=type(e).__name__+': '+str(e)[:300])
def in_root(url):
    p=urllib.parse.urlsplit(url)
    return p.scheme=='https' and p.netloc=='dap.ceda.ac.uk' and urllib.parse.unquote(p.path).startswith(PATH) and not p.query and not p.fragment
def directory_inventory():
    pending=[BASE];seen=set();laz=set();other=set();dirs=[]
    while pending:
        url=pending.pop(0)
        if url in seen:continue
        if len(seen)>=20:raise ValueError('directory cap reached')
        seen.add(url)
        b=get(url,4_000_000);soup=BeautifulSoup(b,'html.parser')
        links=[]
        for a in soup.find_all('a',href=True):
            u=urllib.parse.urljoin(url,a['href'])
            if not in_root(u) or u==url:continue
            links.append(u)
            if u.endswith('/'):pending.append(u)
            elif re.search(r'\.la[sz]$',u,re.I):laz.add(u)
            else:other.add(u)
        dirs.append({'url':url,'bytes':len(b),'sha256':file_sha(b),'in_root_links':len(set(links))})
        if len(laz)>550:raise ValueError('LAZ inventory cap reached')
    return sorted(laz),sorted(other),dirs
def header(url):
    ans={'url':url}
    try:
        with requests.get(url,headers={'Range':'bytes=0-374','Accept-Encoding':'identity','User-Agent':'Academic LAS header inspection'},stream=True,timeout=(15,30)) as q:
            ans['http']=q.status_code
            if q.status_code!=206:raise ValueError('range not honored')
            cr=q.headers.get('Content-Range','')
            if not re.fullmatch(r'bytes 0-374/\d+',cr):raise ValueError('range header mismatch')
            b=q.raw.read(375)
        assert len(b)==375 and b[:4]==b'LASF'
        hs,off=struct.unpack_from('<HI',b,94)
        major,minor=b[24],b[25]
        assert major==1 and minor<=4 and hs>=227 and off>=hs
        xmax,xmin,ymax,ymin,zmax,zmin=struct.unpack_from('<6d',b,179)
        assert xmin<xmax and ymin<ymax and -1000<=zmin<=zmax<=5000
        assert 100000<xmin<xmax<500000 and 300000<ymin<ymax<700000
        n=struct.unpack_from('<I',b,107)[0]
        if minor==4 and hs>=375:
            ext=struct.unpack_from('<Q',b,247)[0]
            if ext:n=ext
        assert n>0
        ans.update(status='OK',version=f'{major}.{minor}',format=b[104]&63,header_size=hs,point_count=n,xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,zmin=zmin,zmax=zmax,sha256_header=file_sha(b))
    except Exception as e:ans.update(status='STOP',error=type(e).__name__+': '+str(e)[:160])
    return ans
try:
    laz,other,dirs=directory_inventory()
    s={'directory_receipts':dirs,'listed_las_laz':len(laz),'listed_other':len(other),'other_examples':other[:12]}
    r['sources']['ceda2019']=s
    assert laz,'no linked LAS/LAZ found'
    (OUT/'file_inventory.json').write_text(json.dumps({'las_laz':laz,'other':other},indent=2))
    with cf.ThreadPoolExecutor(max_workers=8) as ex:heads=list(ex.map(header,laz))
    (OUT/'headers.json').write_text(json.dumps(heads,indent=2))
    good=[x for x in heads if x['status']=='OK']
    s['header_ok']=len(good);s['header_failed']=len(heads)-len(good)
    s['failure_examples']=[x for x in heads if x['status']!='OK'][:5]
    u=unary_union([box(x['xmin'],x['ymin'],x['xmax'],x['ymax']) for x in good])
    T=Transformer.from_crs(4326,2972,always_xy=True)
    rows=[]
    for name,lon,lat in [('paper_station',-52.675,4.041666666666667),('AntWeb_COPAS_locality',-52.67283,4.03792)]:
        p=Point(*T.transform(lon,lat))
        for radius in (100,250,500):
            b=p.buffer(radius)
            rows.append({'locality':name,'radius_m':radius,'header_union_fraction':u.intersection(b).area/b.area,'nearest_header_m':p.distance(u) if not u.is_empty else None,'hits':sum(box(x['xmin'],x['ymin'],x['xmax'],x['ymax']).intersects(b) for x in good)})
    s['locality_screen']=rows
    s['status']='HEADER_SCREEN_COMPLETE' if len(good)==len(heads) else 'HEADER_SCREEN_PARTIAL'
except Exception as e:r['sources'].setdefault('ceda2019',{}).update(status='SOURCE_OR_SCHEMA_STOP',error=type(e).__name__+': '+str(e)[:300])
# Public CSW metadata search, not a raw data retrieval. Limit to records matching the published title.
try:
    endpoint='https://www.guyane-sig.fr/geonetwork/srv/eng/csw'
    query={'service':'CSW','version':'2.0.2','request':'GetRecords','resultType':'results','typeNames':'csw:Record','elementSetName':'full','maxRecords':20,'constraintLanguage':'CQL_TEXT','constraint_language_version':'1.1.0','constraint':"Title LIKE '%Nouragues%' AND Title LIKE '%2015%'"}
    b=get(endpoint+'?'+urllib.parse.urlencode(query),3_000_000)
    root=ET.fromstring(b)
    results=[]
    for el in root.findall('.//{*}Record'):
        vals={}
        for x in el:
            k=x.tag.rsplit('}',1)[-1]
            v=' '.join(t.strip() for t in x.itertext() if t.strip())
            if k in {'identifier','title','references','URI','BoundingBox','abstract'}:vals.setdefault(k,[]).append(v[:800])
        results.append(vals)
    r['sources']['geoportal2015']={'status':'METADATA_ONLY','records':results,'sha256':file_sha(b)}
    (OUT/'csw.xml').write_bytes(b)
except Exception as e:r['sources']['geoportal2015']={'status':'ACCESS_OR_SCHEMA_STOP','error':type(e).__name__+': '+str(e)[:300]}
(OUT/'receipt.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
print('NOURAGUES_GATE '+json.dumps(r,allow_nan=False),flush=True)

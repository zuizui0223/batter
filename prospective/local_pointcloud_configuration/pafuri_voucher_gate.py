"""Original experiment methods and public collection accession, no biological model."""
from pathlib import Path
import csv,io,json,hashlib,re,zipfile,xml.etree.ElementTree as ET
import requests,pymupdf
OUT=Path('pafuri_voucher_output');OUT.mkdir(exist_ok=True)
R={'status':'START','sources':{},'limits':['Date/locality matches are candidates, never verified experimental individuals.','No digit values inferred from occurrence metadata.']}
def get(u,cap=30_000_000,params=None):
    with requests.get(u,params=params,stream=True,timeout=(20,50),headers={'User-Agent':'Academic public specimen catalogue audit'}) as q:
        q.raise_for_status(); b=bytearray()
        for x in q.iter_content(65536):
            b.extend(x)
            if len(b)>cap:raise ValueError('byte cap')
        return bytes(b)
def sha(b):return hashlib.sha256(b).hexdigest()
def paper():
    p=Path('prior/aldridge_1987.pdf')
    assert sha(p.read_bytes())=='e021ba879ff1085615ab1c6127e44a3c7179a18d57bc0da78aaf0039149c83f7'
    d=pymupdf.open(p);r={'pages':len(d),'matches':[]}
    for i,page in enumerate(d):
        t=page.get_text(sort=True);ls=t.splitlines()
        for j,l in enumerate(ls):
            if re.search(r'(?i)specimen|museum|voucher|november|released|recaptur|marked|preserv|killed|collect(?:ed|ion)|acknowledg',l):
                r['matches'].append({'page':i+1,'context':' '.join(ls[max(0,j-1):j+2])[:400]})
    r['status']='REVIEW_READY'
    return r
def norm(x):return re.sub(r'[^a-z0-9]','',str(x).lower())
def pick(row,k):
    return str(row.get(k,'') or '').strip()
def dwca():
    u='https://ipt.sanbi.org.za/archive.do?r=ditsong'
    b=get(u);r={'url':u,'bytes':len(b),'sha256':sha(b),'mode':'DWCA'}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert sum(x.file_size for x in z.infolist())<300_000_000
        meta=[n for n in z.namelist() if n.endswith('meta.xml')];assert len(meta)==1
        root=ET.fromstring(z.read(meta[0]));core=root.find('{*}core')
        fn=core.find('{*}files/{*}location').text
        if fn not in z.namelist():fn=str(Path(meta[0]).parent/fn)
        fields={int(x.get('index')):x.get('term').rsplit('/',1)[-1] for x in core.findall('{*}field') if x.get('index') is not None}
        defaults={x.get('term').rsplit('/',1)[-1]:x.get('default') for x in core.findall('{*}field') if x.get('index') is None and x.get('default') is not None}
        sep=core.get('fieldsTerminatedBy','\t').replace('\\t','\t')
        enc=core.get('encoding','UTF-8')
        quote=core.get('fieldsEnclosedBy','"')
        kw={'delimiter':sep,'quoting':csv.QUOTE_NONE} if not quote else {'delimiter':sep,'quotechar':quote}
        r['fields']=list(fields.values())+list(defaults)
        r['extensions']=[{'rowType':x.get('rowType'),'location':x.findtext('{*}files/{*}location'),'fields':[y.get('term') for y in x.findall('{*}field')]} for x in root.findall('{*}extension')]
        rows=[];total=0;n_bats=0
        with z.open(fn) as f:
            rd=csv.reader(io.TextIOWrapper(f,encoding=enc,errors='strict',newline=''),**kw)
            for _ in range(int(core.get('ignoreHeaderLines','0'))):next(rd)
            for vals in rd:
                total+=1
                if not vals:continue
                row={**defaults,**{v:vals[k] if k<len(vals) else '' for k,v in fields.items()}}
                if pick(row,'order').lower()!='chiroptera':continue
                n_bats+=1
                y=pick(row,'year');date=pick(row,'eventDate')
                if y!='1985' and not (not y and date.startswith('1985')):continue
                rows.append(row)
    r.update(total_records=total,bat_records=n_bats,bat_1985=len(rows))
    return r,rows
def gbif():
    r={'mode':'GBIF_API','dataset':'9a9dcc47-fdca-4881-998a-9596dcedff6a','request_receipts':[]}
    order=json.loads(get('https://api.gbif.org/v1/species/match',2_000_000,{'name':'Chiroptera','rank':'ORDER'}))
    assert order['canonicalName']=='Chiroptera'
    rows=[];offset=0;total=None
    while True:
        params={'datasetKey':r['dataset'],'taxonKey':order['usageKey'],'year':1985,'limit':300,'offset':offset}
        b=get('https://api.gbif.org/v1/occurrence/search',20_000_000,params)
        j=json.loads(b)
        r['request_receipts'].append({'params':params,'sha256':sha(b),'count':j['count'],'n':len(j['results'])})
        if total is None:total=j['count']
        assert j['count']==total and total<=10000
        rows.extend(j['results'])
        if j['endOfRecords']:break
        assert j['results'];offset+=len(j['results'])
    assert len(rows)==total and len({x['key'] for x in rows})==total
    r['bat_1985']=len(rows);r['fields']=sorted({k for x in rows for k in x})
    return r,rows
try:R['sources']['original_paper']=paper()
except Exception as e:R['sources']['original_paper']={'status':'STOP','error':str(e)[:350]}
try:
    try:r,rows=dwca()
    except Exception as e:
        R['dwca_stop']=type(e).__name__+': '+str(e)[:350]
        r,rows=gbif()
    R['sources']['collection']=r
    keys=['catalogNumber','institutionCode','collectionCode','occurrenceID','scientificName','verbatimScientificName','family','genus','species','year','month','day','eventDate','verbatimEventDate','locality','verbatimLocality','municipality','stateProvince','country','recordedBy','identifiedBy','dateIdentified','lifeStage','sex','preparations','basisOfRecord','occurrenceRemarks','eventRemarks','associatedReferences','associatedMedia','dynamicProperties']
    hits=[];all_counts={}
    for x in rows:
        local=' '.join(pick(x,k) for k in ['locality','verbatimLocality','municipality','locationRemarks'])
        if not re.search(r'pafur[iy]|pafourie|crooks\s*corner',local,re.I):continue
        d={k:pick(x,k) for k in keys}
        if 'key' in x:d['gbifKey']=str(x['key'])
        m=d['month'] or (d['eventDate'][5:7] if re.match(r'1985-\d\d',d['eventDate']) else '')
        d['date_stratum']='NOVEMBER' if m in ('11','11.0') else ('OTHER_MONTH' if m else 'MONTH_UNKNOWN')
        d['link_to_experiment']='NOT_ESTABLISHED'
        hits.append(d)
        k=(d['scientificName'],d['date_stratum']);all_counts[k]=all_counts.get(k,0)+1
    r['candidate_rows']=len(hits)
    r['candidate_catalog_ids']=len(set((x['institutionCode'],x['collectionCode'],x['catalogNumber']) for x in hits if x['catalogNumber']))
    r['date_taxon_counts']=[{'taxon':k[0],'date_stratum':k[1],'n':n} for k,n in sorted(all_counts.items())]
    r['nonempty_fields']={k:sum(bool(x[k]) for x in hits) for k in keys}
    r['candidates']=hits
    r['status']='CANDIDATE_LEDGER_READY'
    with (OUT/'pafuri_candidates.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys+['gbifKey','date_stratum','link_to_experiment']);w.writeheader();w.writerows(hits)
except Exception as e:R['sources'].setdefault('collection',{}).update(status='STOP',error=type(e).__name__+': '+str(e)[:350])
R['status']='FINISHED'
(OUT/'receipt.json').write_text(json.dumps(R,indent=2,ensure_ascii=False)+'\n')
# Keep exact collector and catalog provenance; no coordinates. 
print('PAFURI_VOUCHERS '+json.dumps(R,ensure_ascii=False),flush=True)

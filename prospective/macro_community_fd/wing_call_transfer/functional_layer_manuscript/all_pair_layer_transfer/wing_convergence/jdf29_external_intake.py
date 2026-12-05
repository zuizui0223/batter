"""JDF29-E: official public source intake; no fit or inferred strata."""
from pathlib import Path
import urllib.request, urllib.parse, urllib.error, hashlib, io, json, zipfile, csv, re, collections, concurrent.futures, xml.etree.ElementTree as ET
OUT=Path('jdf29_external_intake');OUT.mkdir(exist_ok=True)
HERE=Path(__file__).resolve().parent
traits=json.loads((HERE/'JDF29_INPUT_20261205.json').read_text())['traits']
roster={r['species'] for r in traits}
sha=lambda x:hashlib.sha256(x).hexdigest()
norm=lambda x:re.sub(r'\s+','_',str(x).strip().lower())
def fetch(receipt,k,url,cap=5*1024**2):
    x={'url':url};receipt.setdefault('requests',{})[k]=x
    try:
        with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Academic public-data verification','Accept':'*/*'}),timeout=25) as f:
            b=f.read(cap+1)
            if len(b)>cap:raise ValueError('size cap')
            x.update(http=f.status,bytes=len(b),sha256=sha(b))
            return b
    except Exception as e:
        x['error']=type(e).__name__+': '+str(e)[:200]
        if isinstance(e,urllib.error.HTTPError):x['http']=e.code
        return b''
def obj(r,k,url):
    b=fetch(r,k,url)
    return json.loads(b) if b else {}
def term(x):return x.rsplit('/',1)[-1].rsplit('#',1)[-1]
def schema(rows,fields):
    return {'rows':len(rows),'columns':fields,'nonempty':{c:sum(bool(str(r.get(c,'')).strip()) for r in rows) for c in fields}}
def gbif():
    uuid='6a120427-2c98-40f3-bdb8-e0d6766ef955';base='https://api.gbif.org/v1/'
    r={'doi':'10.15472/s8izyr','dataset':uuid}
    m=obj(r,'dataset',base+'dataset/'+uuid)
    r['metadata']={k:m.get(k) for k in ['key','title','doi','license','type']}
    if not m:r['status']='METADATA_STOP';return r
    assert m['key']==uuid
    ep=[x.get('url') for x in m.get('endpoints',[]) if x.get('type')=='DWC_ARCHIVE']
    r['archive_endpoints']=ep
    if not ep:r['status']='ARCHIVE_ENDPOINT_STOP';return r
    b=fetch(r,'archive',ep[0],15*1024**2)
    if not zipfile.is_zipfile(io.BytesIO(b)):r['status']='ARCHIVE_STOP';return r
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        zz=[x for x in z.infolist() if not x.is_dir()]
        assert sum(x.file_size for x in zz)<50*1024**2 and z.testzip() is None
        r['members']=[{'name':x.filename,'size':x.file_size,'sha256':sha(z.read(x))} for x in zz]
        names={Path(x.filename).name:x.filename for x in zz}
        assert 'meta.xml' in names
        meta=ET.fromstring(z.read(names['meta.xml']))
        r['tables']=[]
        for table in meta:
            kind=table.tag.rsplit('}',1)[-1]
            if kind not in ('core','extension'):continue
            ns={'d':'http://rs.tdwg.org/dwc/text/'}
            loc=table.find('d:files/d:location',ns).text
            fields={int(x.attrib['index']):term(x.attrib['term']) for x in table.findall('d:field',ns) if 'index' in x.attrib and 'term' in x.attrib}
            for t in ('id','coreid'):
                v=table.find('d:'+t,ns)
                if v is not None and 'index' in v.attrib:
                    fields.setdefault(int(v.attrib['index']),t)
            sep=table.attrib.get('fieldsTerminatedBy','\\t').replace('\\t','\t')
            quote=table.attrib.get('fieldsEnclosedBy','"')
            if not quote:quote='"'
            enc=table.attrib.get('encoding','UTF-8')
            rr=list(csv.reader(io.StringIO(z.read(loc).decode(enc)),delimiter=sep,quotechar=quote))
            rr=rr[int(table.attrib.get('ignoreHeaderLines','0')):]
            rows=[{c:row[i] if i<len(row) else '' for i,c in fields.items()} for row in rr if row]
            result={'kind':kind,'file':loc,'rowType':table.attrib.get('rowType'),**schema(rows,list(fields.values()))}
            if kind=='core':
                spp=collections.Counter(norm(x.get('scientificName','')) for x in rows)
                # scientificName can contain authorship, prefer explicit genus+specificEpithet.
                exact=collections.Counter(norm(x.get('genus','')+' '+x.get('specificEpithet','')) if x.get('genus') and x.get('specificEpithet') else norm(' '.join(x.get('scientificName','').split()[:2])) for x in rows)
                result['species_counts']=dict(exact);result['JDF29_overlap_counts']={s:n for s,n in exact.items() if s in roster}
                # Only check field-level evidence: no coordinates, specimen IDs or free-text personal information emitted.
                candidate=['eventID','parentEventID','samplingProtocol','samplingEffort','sampleSizeValue','sampleSizeUnit','habitat','eventDate','minimumDistanceAboveSurfaceInMeters','maximumDistanceAboveSurfaceInMeters','minimumElevationInMeters','maximumElevationInMeters','measurementType','measurementValue','measurementUnit','occurrenceRemarks','eventRemarks','fieldNotes','dynamicProperties','locality','verbatimLocality']
                result['key_census']={c:{'nonempty':sum(bool(x.get(c,'').strip()) for x in rows),'unique_nonempty':len({x.get(c,'').strip() for x in rows if x.get(c,'').strip()})} for c in candidate}
                result['layer_tokens']={c:sum(bool(re.search(r'(?i)\b(dosel|subdosel|sotobosque|canopy|understor(?:y|ey)|subcanopy|estrato|triple.high)\b',x.get(c,''))) for x in rows) for c in ['samplingProtocol','habitat','occurrenceRemarks','eventRemarks','fieldNotes','dynamicProperties','locality','verbatimLocality']}
                result['explicit_height_columns']=[c for c in fields.values() if re.search('aboveSurface|height|stratum|layer',c,re.I)]
            else:
                for c in ['measurementType','measurementUnit','measurementMethod']:
                    if c in fields.values():
                        result[c]=dict(collections.Counter(x.get(c,'') for x in rows))
            r['tables'].append(result)
        # Retain source meta.xml only; original archive hash and schema census in receipt.
        (OUT/'magdalena_meta.xml').write_bytes(z.read(names['meta.xml']))
    r['status']='ORIGINAL_ARCHIVE_AUDITED'
    return r
def dryad():
    base='https://datadryad.org';doi='10.5061/dryad.cjsxksn6m';r={'doi':doi}
    def href(j,k):
        u=j.get('_links',{}).get(k,{}).get('href','')
        return urllib.parse.urljoin(base,u) if u else ''
    m=obj(r,'metadata',base+'/api/v2/datasets/doi%3A'+urllib.parse.quote(doi,safe=''))
    if not m:r['status']='METADATA_STOP';return r
    r['metadata']={k:m.get(k) for k in ['title','identifier','publicationDate','license','versionNumber']}
    url=href(m,'stash:versions')
    assert url.startswith(base+'/api/')
    vv=obj(r,'versions',url).get('_embedded',{}).get('stash:versions',[])
    vv=[x for x in vv if x.get('versionNumber') is not None and x.get('publicationDate')]
    if not vv:r['status']='VERSION_STOP';return r
    v=max(vv,key=lambda x:int(x['versionNumber']))
    vid=v.get('id') or int(re.search(r'/versions/(\d+)',href(v,'self')).group(1))
    r['version']={'id':vid,'number':v['versionNumber'],'date':v['publicationDate']}
    url=href(v,'stash:files') or base+f'/api/v2/versions/{vid}/files'
    assert url.startswith(base+'/api/')
    j=obj(r,'manifest',url);ff=j.get('_embedded',{}).get('stash:files',[])
    if not ff:r['status']='MANIFEST_STOP';return r
    assert len(ff)==int(j.get('total',len(ff)))
    r['manifest']=[{k:x.get(k) for k in ['path','size','digest','digestType']} for x in ff]
    if sum(int(x['size']) for x in ff)>40*1024**2:r['status']='ARCHIVE_SIZE_STOP';return r
    url=href(v,'stash:download') or base+f'/api/v2/versions/{vid}/download'
    assert url.startswith(base+'/api/')
    b=fetch(r,'archive',url,40*1024**2)
    if not zipfile.is_zipfile(io.BytesIO(b)):r['status']='ARCHIVE_STOP';return r
    r['members']={};r['tables']={}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        zz=[x for x in z.infolist() if not x.is_dir()]
        assert z.testzip() is None and sum(x.file_size for x in zz)<=50*1024**2
        manifest={Path(x['path']).name:x for x in ff}
        assert len(zz)==len(manifest)==len(ff) and set(manifest)=={Path(x.filename).name for x in zz}
        for x in zz:
            name=Path(x.filename).name;raw=z.read(x);entry=manifest[name];alg=str(entry['digestType']).lower().replace('-','')
            assert len(raw)==int(entry['size']) and hashlib.new(alg,raw).hexdigest()==str(entry['digest']).lower()
            r['members'][name]={'bytes':len(raw),'sha256':sha(raw),'official_digest_verified':True}
            (OUT/('erasmy_'+name)).write_bytes(raw)
            if name.lower().endswith(('.csv','.txt','.tsv')):
                try:txt=raw.decode('utf-8-sig')
                except UnicodeDecodeError:txt=raw.decode('latin-1')
                if not txt.strip():continue
                if name.lower().startswith('readme'):
                    r['readme_files']=r.get('readme_files',[])+[name]
                    continue
                try:
                    dia=csv.Sniffer().sniff(txt[:10000],delimiters=',;\t')
                    it=csv.DictReader(io.StringIO(txt),dialect=dia);rows=list(it)
                    if not it.fieldnames or any(None in q for q in rows):raise ValueError('not rectangular')
                    r['tables'][name]=schema(rows,it.fieldnames)
                except Exception as e:r['tables'][name]={'parse_stop':str(e)[:120]}
    r['status']='ORIGINAL_ARCHIVE_AUDITED'
    return r
def guard(f):
    try:return f()
    except Exception as e:return {'status':'PARSE_STOP','error':type(e).__name__+': '+str(e)[:200]}
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
    a,b=pool.map(guard,[gbif,dryad])
out={'magdalena':a,'erasmy':b}
(OUT/'receipt.json').write_text(json.dumps(out,indent=2,ensure_ascii=False))
print('JDF29_EXTERNAL_RECEIPT',json.dumps(out,ensure_ascii=False),flush=True)

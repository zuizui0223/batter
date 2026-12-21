"""Bounded public API fallback: 16 country queries, not all Africa/Asia.
Capture IDs, query/page counts, hashes and data. No DOI; do not present as a GBIF download.
"""
import concurrent.futures,csv,hashlib,io,json,pathlib,sys,time,urllib.parse,urllib.request,zipfile
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
countries=['ID','MY','PH','TH','VN','CN','IN','JP','ZA','KE','CM','GH','NG','UG','TZ','MG']
fields='gbifID datasetKey occurrenceID species speciesKey scientificName taxonRank family genus countryCode decimalLatitude decimalLongitude coordinateUncertaintyInMeters eventDate year month day basisOfRecord occurrenceStatus individualCount license issue'.split()
api='https://api.gbif.org/v1/occurrence/search?'
base=dict(taxonKey=734,hasCoordinate='true',hasGeospatialIssue='false',occurrenceStatus='PRESENT')
def page(c,offset,limit):
    url=api+urllib.parse.urlencode(dict(base,country=c,offset=offset,limit=limit))
    for i in range(6):
        try:
            req=urllib.request.Request(url,headers={'User-Agent':'Batter macroecology research regional intake'})
            with urllib.request.urlopen(req,timeout=90) as r: blob=r.read()
            return json.loads(blob),hashlib.sha256(blob).hexdigest()
        except Exception:
            if i==5:raise
            time.sleep(min(60,2**i))
def country(c):
    checkpoint=out/(c+'.json')
    if checkpoint.exists():
        return tuple(json.loads(checkpoint.read_text()))
    start,_=page(c,0,0);n=start['count'];assert n<100000
    rows=[];receipts=[]
    for offset in range(0,n,300):
        j,digest=page(c,offset,300)
        assert j['count']==n and len(j['results'])==min(300,n-offset),(c,offset,n,j['count'],len(j['results']))
        receipts.append(dict(offset=offset,rows=len(j['results']),sha256=digest))
        for x in j['results']:
            x['gbifID']=x['key'];x['issue']=';'.join(x.get('issues',[]));rows.append({k:x.get(k) for k in fields})
        time.sleep(0.5)
    end,_=page(c,0,0);assert end['count']==n and len({r['gbifID'] for r in rows})==n,c
    print(c,n,'complete',flush=True)
    checkpoint.write_text(json.dumps([c,n,rows,receipts]))
    return c,n,rows,receipts
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:res=list(ex.map(country,countries))
allrows=[r for _,_,rows,_ in res for r in rows];assert len({r['gbifID'] for r in allrows})==len(allrows)
s=io.StringIO();w=csv.DictWriter(s,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(allrows)
with zipfile.ZipFile(out/'occurrence.zip','w',zipfile.ZIP_DEFLATED) as z:z.writestr('regional_api_snapshot.csv',s.getvalue())
for c in countries:(out/(c+'.json')).unlink()
receipt=dict(status='API_SNAPSHOT',doi=None,totalRecords=len(allrows),scope='16 selected countries; complete API pagination at acquisition, not continent census',query=base,countries={c:dict(query_count=n,rows=len(rows),pages=rr) for c,n,rows,rr in res})
(out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')

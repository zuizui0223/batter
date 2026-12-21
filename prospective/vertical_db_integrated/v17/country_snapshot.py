"""One-country GBIF public API acquisition. Save a validated prefix if the time budget expires.
Never call a partial acquisition a census. Country artifacts are independent and immutable."""
import csv, hashlib, io, json, pathlib, time, urllib.parse, urllib.request, sys, zipfile
COUNTRIES="ID MY PH TH VN CN IN JP ZA KE CM GH NG UG TZ MG".split()
FIELDS="gbifID datasetKey occurrenceID species speciesKey scientificName taxonRank family genus countryCode decimalLatitude decimalLongitude coordinateUncertaintyInMeters eventDate year month day basisOfRecord occurrenceStatus individualCount license issue".split()
QUERY=dict(taxonKey=734,hasCoordinate='true',hasGeospatialIssue='false',occurrenceStatus='PRESENT')
def fetch(country,offset,limit):
    url='https://api.gbif.org/v1/occurrence/search?'+urllib.parse.urlencode(dict(QUERY,country=country,offset=offset,limit=limit))
    for i in range(4):
        try:
            req=urllib.request.Request(url,headers={'User-Agent':'Batter macroecology regional occurrence research'})
            with urllib.request.urlopen(req,timeout=55) as r: data=r.read()
            return json.loads(data),hashlib.sha256(data).hexdigest()
        except Exception:
            if i==3: raise
            time.sleep(2**i)
def acquire(country,out,budget=1800,max_rows=99000):
    assert country in COUNTRIES
    out.mkdir(parents=True,exist_ok=True)
    started=time.monotonic(); begin,_=fetch(country,0,0); n=begin['count']
    rows=[]; ids=set(); pages=[]; stop='complete'
    for offset in range(0,min(n,max_rows),300):
        if time.monotonic()-started>budget:
            stop='time_budget';break
        limit=min(300,min(n,max_rows)-offset)
        try:j,h=fetch(country,offset,limit)
        except Exception as e:
            print(country,offset,type(e).__name__,flush=True);stop='request_error';break
        if j['count']!=n or len(j['results'])!=limit:
            stop='count_or_page_changed';break
        pp=[]
        for x in j['results']:
            x['gbifID']=str(x['key']); x['issue']=';'.join(x.get('issues',[]))
            pp.append({k:x.get(k) for k in FIELDS})
        keys={x['gbifID'] for x in pp}
        if len(keys)!=len(pp) or keys&ids or any(x['countryCode']!=country for x in pp):
            stop='duplicate_or_country_mismatch';break
        rows.extend(pp);ids.update(keys);pages.append(dict(offset=offset,rows=len(pp),sha256=h))
        if len(pages)%20==0:print(country,len(rows),n,flush=True)
        time.sleep(.3)
    if stop=='complete' and len(rows)!=n:stop='api_offset_cap'
    if stop=='complete':
        try:
            end,_=fetch(country,0,0)
            if end['count']!=n:stop='end_count_changed'
        except Exception:stop='end_count_unverified'
    assert len(rows)==len(ids)==sum(p['rows'] for p in pages)
    with (out/'records.tsv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=FIELDS,delimiter='\t');w.writeheader();w.writerows(rows)
    receipt=dict(country=country,query=QUERY,query_count=n,rows=len(rows),status=stop,pages=pages,sha256=hashlib.sha256((out/'records.tsv').read_bytes()).hexdigest())
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(country,n,len(rows),stop,flush=True)
def merge(root,out):
    out.mkdir(parents=True,exist_ok=True)
    receipts={};all_ids=set();total=0
    with (out/'merged.tsv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=FIELDS,delimiter='\t');w.writeheader()
        for c in COUNTRIES:
            d=root/('gbif-v17-country-'+c)
            if not (d/'receipt.json').exists():
                receipts[c]=dict(status='missing_artifact',rows=0);continue
            r=json.loads((d/'receipt.json').read_text());assert r['country']==c and r['query']==QUERY
            assert hashlib.sha256((d/'records.tsv').read_bytes()).hexdigest()==r['sha256']
            n=0
            with (d/'records.tsv').open() as src:
                for row in csv.DictReader(src,delimiter='\t'):
                    assert row['gbifID'] not in all_ids and row['countryCode']==c
                    all_ids.add(row['gbifID']);w.writerow(row);n+=1
            assert n==r['rows'];total+=n;receipts[c]=r
    assert total>0
    with zipfile.ZipFile(out/'occurrence.zip','w',zipfile.ZIP_DEFLATED) as z:z.write(out/'merged.tsv','regional_api_snapshot.csv')
    (out/'merged.tsv').unlink()
    receipt=dict(status='API_SNAPSHOT',doi=None,totalRecords=total,scope='16 requested countries; validated prefixes only where incomplete; never a census',query=QUERY,countries=receipts)
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps({c:[r['status'],r['rows']] for c,r in receipts.items()},indent=2))
if __name__=='__main__':
    if sys.argv[1]=='merge':merge(pathlib.Path(sys.argv[2]),pathlib.Path(sys.argv[3]))
    else:acquire(sys.argv[1],pathlib.Path(sys.argv[2]))

"""Download complete Zenodo source files, verify advertised checksum, preserve parsed raw rows.
No horizontal record enters the vertical validation frame. No implicit zero filling."""
import pathlib,sys,json,hashlib,urllib.request,sqlite3,time,re
import pandas as pd
db,out=map(pathlib.Path,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True)
records={'7740421':'Borneo logging bat activity (Yoh et al.)','21808015':'Cansiglio forest bat activity','4020697':'Borneo LiDAR structure'}
MAX_BYTES=100_000_000
def download(url):
    for attempt in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'BatVerticalDB scholarly data retrieval'}),timeout=120) as f:
                return f.read(MAX_BYTES+1)
        except Exception:
            if attempt==2:raise
            time.sleep(3*(attempt+1))
receipts=[]
with sqlite3.connect(db) as c:
    c.execute('create table int_community_source_files_v19 (record_id text, doi text, filename text, byte_count integer, sha256 text, advertised_checksum text, license text, scope text, status text, primary key(record_id,filename))')
    c.execute('create table int_community_raw_rows_v19 (record_id text, filename text, sheet text, row_number integer, row_json text, primary key(record_id,filename,sheet,row_number))')
    for rid,scope in records.items():
        rec={'record_id':rid,'scope':scope,'files':[]}
        try:
            meta=json.loads(download('https://zenodo.org/api/records/'+rid))
            doi=meta.get('doi') or meta.get('metadata',{}).get('doi')
            lic=meta.get('metadata',{}).get('license',{});lic=lic.get('id') if isinstance(lic,dict) else str(lic)
            rec.update(doi=doi,license=lic,title=meta.get('metadata',{}).get('title'))
            folder=out/rid;folder.mkdir(exist_ok=True)
            (folder/'record.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2))
            for f in meta.get('files',[]):
                name=f['key']; entry={'name':name,'size':f.get('size'),'checksum':f.get('checksum')};rec['files'].append(entry)
                if rid=='4020697' and name.lower().endswith(('.tif','.tiff','.zip')):
                    entry['status']='large_raster_deferred_metadata_only';continue
                if f.get('size',MAX_BYTES+1)>MAX_BYTES:
                    entry['status']='oversize_not_downloaded';continue
                if pathlib.Path(name).name!=name:
                    entry['status']='unsafe_path';continue
                try:
                    c.execute('savepoint file_parse')
                    raw=download(f['links']['self'])
                    assert len(raw)==f['size']
                    alg,expected=f['checksum'].split(':',1);assert hashlib.new(alg,raw).hexdigest()==expected
                    sha=hashlib.sha256(raw).hexdigest();path=folder/name;path.write_bytes(raw)
                    tables={}
                    if name.lower().endswith(('.csv','.tsv')):
                        tables={'data':pd.read_csv(path,sep='\t' if name.lower().endswith('.tsv') else ',',dtype=str,keep_default_na=False)}
                    elif name.lower().endswith(('.xlsx','.xls')):
                        tables=pd.read_excel(path,sheet_name=None,dtype=str,keep_default_na=False)
                    n=0
                    for sheet,df in tables.items():
                        columns=list(map(str,df.columns))
                        rows=((rid,name,str(sheet),i+2,json.dumps(dict(zip(columns,row)),ensure_ascii=False,default=str)) for i,row in enumerate(df.itertuples(index=False,name=None)))
                        c.executemany('insert into int_community_raw_rows_v19 values (?,?,?,?,?)',rows)
                        n+=len(df);entry.setdefault('tables',[]).append({'sheet':str(sheet),'rows':len(df),'columns':columns})
                    status='parsed_raw_rows' if tables else 'verified_file_unparsed'
                    c.execute('insert into int_community_source_files_v19 values (?,?,?,?,?,?,?,?,?)',(rid,doi,name,len(raw),sha,f['checksum'],lic,scope,status))
                    entry.update(status=status,sha256=sha,rows=n)
                    c.execute('release file_parse')
                except Exception as e:
                    c.execute('rollback to file_parse');c.execute('release file_parse')
                    entry.update(status='file_error',error=repr(e))
        except Exception as e:rec.update(status='record_error',error=repr(e))
        receipts.append(rec)
    assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
    assert c.execute("select count(distinct landscape_id) from int_default_frame_v9 where tier='A'").fetchone()[0]==31
(out/'community_receipt_v19.json').write_text(json.dumps(receipts,ensure_ascii=False,indent=2))
print(json.dumps(receipts,ensure_ascii=False,indent=2))

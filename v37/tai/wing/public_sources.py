"""Review public species data only. No credentials or write access."""
import io,requests,re,zipfile,hashlib,openpyxl
def show(rows):
    for i,row in enumerate(rows):
        line='|'.join(str(v or '') for v in row) if not isinstance(row,str) else row
        if i<2 or re.search('epomops|hypsignathus|myonycteris|nanonycteris|scotonycteris|casinycteris',line,re.I):
            print('ROW',i+1,line[:650])
def parse(name,b):
    print('FILE',name,len(b),hashlib.sha256(b).hexdigest())
    if name.lower().endswith('.xlsx'):
        for t in openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True):
            print('SHEET',t.title)
            show(t.values)
    elif name.lower().endswith(('.csv','.tsv','.txt')):
        show(b.decode('utf8','replace').splitlines())
    elif zipfile.is_zipfile(io.BytesIO(b)):
        z=zipfile.ZipFile(io.BytesIO(b))
        for x in z.infolist():
            if x.filename.lower().endswith(('.xlsx','.csv','.tsv','.txt')) and x.file_size<30000000:
                parse(x.filename,z.read(x))
            else:print('SKIP',x.filename)
def get(url):
    r=requests.get(url,timeout=35)
    print('URL',url,r.status_code)
    r.raise_for_status()
    return r
for url in ['https://datadryad.org/downloads/file_stream/561736','https://datadryad.org/api/v2/files/561736/download','https://zenodo.org/api/records/4309198','https://zenodo.org/records/4309198/export/json']:
    try:
        r=get(url)
        if 'dryad' in url:
            parse('conenna.csv',r.content)
        else:
            files=r.json()['files']
            for n in (files['entries'] if isinstance(files,dict) else [f['key'] for f in files]):
                print('NAME',n)
                if n.lower().endswith(('.csv','.zip','.xlsx','.txt')):parse(n,get('https://zenodo.org/records/4309198/files/'+n+'?download=1').content)
    except Exception as e:print(str(e)[:160])

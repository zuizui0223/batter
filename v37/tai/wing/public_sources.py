"""Review public species data only. No credentials or write access."""
import io,requests,re,zipfile,hashlib,openpyxl
def show(rows):
    for i,row in enumerate(rows):
        if i>50000: break
        line='|'.join(str(v if v is not None else '') for v in row) if not isinstance(row,str) else row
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
    r=requests.get(url,timeout=12)
    print('URL',url,r.status_code)
    r.raise_for_status()
    return r
def crane():
    r=get('https://zenodo.org/api/records/4309198').json()
    print('RECORD',r['id'],r['metadata']['title'],r.get('links',{}).get('latest'))
    for f in r['files']:
        print('NAME',f['key'],f['links'])
        parse(f['key'],get(f['links']['self']).content)
def catalogue():
    r=get('https://archive.org/advancedsearch.php?q=title%3A%28catalogue+chiroptera%29+AND+year%3A1912&fl%5B%5D=identifier&rows=12&output=json').json()
    print('BOOKS',r['response']['docs'])
    for doc in r['response']['docs'][:3]:
        i=doc['identifier']
        try:
            t=get('https://archive.org/download/'+i+'/'+i+'_djvu.txt').content.decode('utf8','replace')
            print('BOOK',i,len(t))
            for m in list(re.finditer(r'(?im)^.{0,12}(?:Epomops b|Hypsignathus m|Nanonycteris v|Scotonycteris [oz]|Myonycteris [tl])',t))[:35]:
                print('INDEX',m.start(),repr(t[m.start():m.start()+66]))
        except Exception as e:print(str(e)[:100])
import signal
def deadline(*args):raise TimeoutError('source timeout')
signal.signal(signal.SIGALRM,deadline)
for fn in [crane,catalogue]:
    signal.alarm(45)
    try:fn()
    except Exception as e:print(str(e)[:160])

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
    r=requests.get(url,timeout=35)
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
    import base64,concurrent.futures
    from PIL import Image
    doc='catalogueofchiro01brit'
    def page(i):
        try:
            b=get(f'https://archive.org/download/{doc}/page/{i}/mode/1up.jpg').content
            im=Image.open(io.BytesIO(b)).convert('L')
            im.thumbnail((1320,1960))
            buf=io.BytesIO()
            im.save(buf,'JPEG',quality=65)
            data=base64.b64encode(buf.getvalue()).decode()
            for j in range(0,len(data),8000):print(f'PAGE{i}_{j} '+data[j:j+8000])
        except Exception as e:print('failed',i,str(e)[:100])
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        list(pool.map(page,[503,504,513,573,575,585,583,566,562]))
if __name__=='__main__':
    import sys
    if '--crane' in sys.argv:crane()
    else:catalogue()

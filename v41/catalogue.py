import pymupdf as pdf,requests,re,hashlib,base64,zlib
def get(url):
    r=requests.get(url,timeout=65)
    print(url,r.status_code,len(r.content),hashlib.sha256(r.content).hexdigest())
    r.raise_for_status()
    return r.content
def output(n,t):
    s=base64.b64encode(zlib.compress(t)).decode()
    for j in range(0,len(s),8000): print(f'BIN{n}_{j} '+s[j:j+8000])
try:
    b=get('https://repository.naturalis.nl/pub/317869/ZV1962058001.pdf')
    d=pdf.open(stream=b,filetype='pdf')
    for i,p in enumerate(d):
        s=p.get_text()
        if re.search('fifth digit|third digit|metacarpal|phal[a-z]+x',s,re.I):
            print('TABLE',i+1,len(s))
            lines=s.splitlines()
            output(i+1,s.encode())
except Exception as e:print(str(e)[:130])
url='https://archive.org/download/catalogueofchiro01brit/'
t=get(url+'catalogueofchiro01brit_djvu.txt').decode('utf8','replace')
for i,s in enumerate(t.splitlines()):
    if re.search(r'jagori|luzonien|spelaea|spelaea|spele?a|brachyotis|leucopterus|macroglossus minim|amplexicaudatus|eonycteris',s,re.I) and i>7000:
        print('IDX',i,s[:120])

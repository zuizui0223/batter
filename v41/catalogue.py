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
    for i in [42,54,103,119,151,169,174,179,221,242,261]:
        pg=d[i-1]
        img=pg.get_pixmap(matrix=pdf.Matrix(2,2),colorspace=pdf.csGRAY)
        output(i,img.tobytes('jpeg',jpg_quality=78))
except Exception as e:print(str(e)[:130])
url='https://archive.org/download/catalogueofchiro01brit/'
t=get(url+'catalogueofchiro01brit_djvu.txt').decode('utf8','replace')
for i,s in enumerate(t.splitlines()):
    if any(a<i<b for a,b in [(11000,13000),(73000,76000),(82100,83000),(83900,86000),(42000,44000)]) and re.search('measurements|external meas|pp\\. ',s,re.I):
        print('IDX',i,s[:100])
from PIL import Image
from io import BytesIO
for i in [48,635,636,675,743,768]:
    try:
        im=Image.open(BytesIO(get(url+f'page/{i}/mode/1up.jpg'))).convert('L')
        im.thumbnail((1250,1950))
        buf=BytesIO()
        im.save(buf,'JPEG',quality=72)
        output(1000+i,buf.getvalue())
    except Exception as e:print('failed',i,str(e)[:100])

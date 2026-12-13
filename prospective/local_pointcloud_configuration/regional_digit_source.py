"""Bounded public source audit for adult Nycteris digit tables and Pafuri vouchers."""
from pathlib import Path
import io,json,hashlib,base64,re,zipfile,subprocess,tempfile
import requests,pymupdf
from docx import Document
OUT=Path('regional_digit_output');OUT.mkdir(exist_ok=True)
R={'status':'START','sources':{}}
def get(u,cap=20_000_000):
    with requests.get(u,stream=True,timeout=(20,60),headers={'User-Agent':'Public scholarly data accession'}) as q:
        q.raise_for_status();b=bytearray()
        for x in q.iter_content(65536):
            b.extend(x)
            if len(b)>cap:raise ValueError('byte cap')
        return bytes(b)
def sha(b):return hashlib.sha256(b).hexdigest()
def emit_image(page,blob):
    enc=base64.b64encode(blob).decode()
    for k in range(0,len(enc),8000):print(f'NYCTERIS_IMAGE {page} {k//8000} {enc[k:k+8000]}',flush=True)
def nycteris():
    u='https://www.zobodat.at/pdf/Bonner-Zoologische-Beitraege_48_0123-0166.pdf'
    b=get(u);assert b.startswith(b'%PDF-')
    d=pymupdf.open(stream=b,filetype='pdf')
    assert len(d) in (44,45)
    first=d[0].get_text()
    assert 'Cakenberghe' in first and 'thebaica' in first and '1998' in first
    (OUT/'nycteris_1998.pdf').write_bytes(b)
    rec={'status':'VERIFIED_PDF','url':u,'bytes':len(b),'sha256':sha(b),'pages':len(d),'table_pages':[]}
    for idx in (1,13,14,15):
        p=d[idx];t=p.get_text(sort=True)
        (OUT/f'nycteris_page_{idx+1}.txt').write_text(t)
        print('NYCTERIS_TEXT '+json.dumps({'pdf_page_1based':idx+1,'text':t}),flush=True)
        if idx in (13,14,15):
            pix=p.get_pixmap(matrix=pymupdf.Matrix(1.8,1.8),colorspace=pymupdf.csGRAY)
            v=pix.tobytes('png');(OUT/f'nycteris_page_{idx+1}.png').write_bytes(v)
            rec['table_pages'].append({'pdf_page_1based':idx+1,'sha256_image':sha(v)})
            emit_image(idx+1,v)
    return rec
def plos():
    u='https://journals.plos.org/plosone/article/file?id=10.1371%2Fjournal.pone.0041744.s001&type=supplementary'
    b=get(u,6_000_000)
    rec={'url':u,'bytes':len(b),'sha256':sha(b)}
    rows=[]
    if zipfile.is_zipfile(io.BytesIO(b)):
        doc=Document(io.BytesIO(b));(OUT/'taylor2012_s001.docx').write_bytes(b)
        for i,t in enumerate(doc.tables):
            cells=[[c.text for c in row.cells] for row in t.rows]
            for j,row in enumerate(cells):
                if any(re.search('pafuri',s,re.I) for s in row):
                    rows.append({'table':i,'row':j,'header':cells[:2],'cells':row})
        rec['format']='DOCX';rec['table_count']=len(doc.tables)
    elif b.startswith(b'\xd0\xcf\x11\xe0'):
        p=OUT/'taylor2012_s001.doc';p.write_bytes(b)
        x=subprocess.run(['antiword','-w','0',str(p)],capture_output=True,text=True,check=True)
        t=x.stdout
        (OUT/'taylor2012_s001.txt').write_text(t)
        ls=t.splitlines()
        for i,s in enumerate(ls):
            if 'pafuri' in s.lower():rows.append({'line':i+1,'context':ls[max(0,i-2):i+6]})
        rec['format']='DOC'
    elif b.startswith(b'%PDF-'):
        d=pymupdf.open(stream=b,filetype='pdf');(OUT/'taylor2012_s001.pdf').write_bytes(b)
        for i,p in enumerate(d):
            t=p.get_text(sort=True)
            if 'pafuri' in t.lower():
                rows.append({'pdf_page_1based':i+1,'text':t[:8000]})
                pix=p.get_pixmap(matrix=pymupdf.Matrix(1.6,1.6),colorspace=pymupdf.csGRAY).tobytes('png')
                (OUT/f'taylor_page_{i+1}.png').write_bytes(pix)
        rec['format']='PDF'
    else:raise ValueError('unrecognized supplement format')
    rec['pafuri_rows']=rows
    rec['status']='SOURCE_REVIEW_READY' if rows else 'NO_PAFURI_ROWS_DETECTED'
    return rec
for k,fn in [('nycteris1998',nycteris),('taylor2012_tableS1',plos)]:
    try:R['sources'][k]=fn()
    except Exception as e:R['sources'][k]={'status':'SOURCE_OR_SCHEMA_STOP','error':type(e).__name__+': '+str(e)[:350]}
R['status']='FINISHED';(OUT/'receipt.json').write_text(json.dumps(R,indent=2)+'\n')
print('REGIONAL_DIGIT '+json.dumps(R),flush=True)

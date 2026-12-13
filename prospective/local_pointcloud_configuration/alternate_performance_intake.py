"""Bounded alternate performance source intake, no response modeling."""
from pathlib import Path
import json,hashlib,io
import requests,pymupdf
OUT=Path('alternative_performance_output');OUT.mkdir(exist_ok=True)
r={'status':'START','sources':{},'limits':['PDF source audit only; no unverified table transcription, graph digitization, OCR or response modeling.']}
def get(url,cap):
    with requests.get(url,stream=True,timeout=(20,45),headers={'User-Agent':'Academic public source verification'}) as q:
        q.raise_for_status();b=bytearray()
        for x in q.iter_content(65536):
            b.extend(x)
            if len(b)>cap:raise ValueError('byte cap')
        return bytes(b)
try:
    m=json.loads(get('https://zenodo.org/api/records/13515173',4_000_000))
    assert m['id']==13515173 and m['metadata']['title']=='Morphology, Echolocation and Resource Partitioning in Insectivorous Bats'
    f=next(f for f in m['files'] if f['key']=='Aldridge and Rautenbach - 1987 - Morphology, Echolocation and Resource Partitioning.pdf')
    b=get(f['links']['self'],8_000_000)
    assert len(b)==f['size'] and hashlib.md5(b).hexdigest()=='cd02329a3f08f7cc52aaed02e2e7b53b'
    p=OUT/'aldridge_1987.pdf';p.write_bytes(b)
    doc=pymupdf.open(stream=b,filetype='pdf')
    pages=[]
    for i,page in enumerate(doc):
        t=page.get_text(sort=True)
        # Source inventory only; do not extract values from ambiguous text.
        lines=t.splitlines()
        mentions=[x[:160] for x in lines if 'table' in x.lower() or 'manoeuvr' in x.lower() or 'obstacle' in x.lower()]
        pages.append({'page':i+1,'characters':len(t),'table_or_performance_mentions':mentions[:12]})
    r['sources']['aldridge_1987']={'status':'VERIFIED_PDF_REVIEW_REQUIRED','doi':'10.2307/4947','archive_doi':'10.5281/zenodo.13515173','sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b),'pages':pages}
except Exception as e:r['sources']['aldridge_1987']={'status':'STOP','error':type(e).__name__+': '+str(e)[:300]}
r['status']='INTAKE_COMPLETE'
(OUT/'receipt.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
print('ALT_PERFORMANCE '+json.dumps(r,allow_nan=False),flush=True)

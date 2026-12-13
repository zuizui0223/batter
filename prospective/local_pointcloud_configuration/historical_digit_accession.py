"""Public-domain catalogue accession; existing PDF text layer only, not OCR."""
from pathlib import Path
import requests,hashlib,json,re,unicodedata
import pymupdf
OUT=Path('historical_digit_output');OUT.mkdir(exist_ok=True)
R={'status':'START','sources':[],'limits':['Historical binomials and measurements are candidates, not automatically taxonomic equivalents.','Embedded text may contain OCR errors; every numeric candidate requires image review.']}
URLS=['https://darwin-online.org.uk/converted/pdf/1878_Dobson_CatalogueChiroptera_A3995.pdf','https://upload.wikimedia.org/wikipedia/commons/3/3b/Catalogue_of_the_Chiroptera_in_the_collection_of_the_British_Museum_%28IA_cu31924024782991%29.pdf']
TARGETS={'rhinolophus_hildebrandti':r'hildebrandti{1,2}','rhinolophus_fumigatus':'fumigatus','rhinolophus_landeri':'landeri','rhinolophus_swinnyi':'swinnyi','hipposideros_caffer':r'caffer|cafer','hipposideros_commersoni':r'commersoni{1,2}','nycteris_thebaica':r'thebaica|thebaicus|capensis','myotis_bocagei':r'bocagei{1,2}|bocagii','pipistrellus_rueppellii':r'rueppellii?|r[üu]ppellii?|r[üu]ppelli','pipistrellus_nanus':r'nanus|nana','pipistrellus_rusticus':'rusticus','eptesicus_capensis':'capensis','eptesicus_zuluensis':'zuluensis','nycticeius_schlieffeni':'schlieffeni','scotophilus_borbonicus':'borbonicus','scotophilus_dingani':r'dingani{1,2}','tadarida_pumila':r'pumila|pumilus'}
def save():
    (OUT/'receipt.json').write_text(json.dumps(R,indent=2,ensure_ascii=False)+'\n')
    print('HISTORICAL_DIGIT '+json.dumps(R,ensure_ascii=False),flush=True)
def get(u):
    with requests.get(u,stream=True,timeout=(20,70),headers={'User-Agent':'Public-domain scientific catalogue source audit'}) as q:
        q.raise_for_status();b=bytearray()
        for v in q.iter_content(65536):
            b.extend(v)
            if len(b)>110_000_000:raise ValueError('PDF byte cap')
        return bytes(b)
try:
    doc=None
    for u in URLS:
        z={'url':u};R['sources'].append(z)
        try:
            b=get(u);assert b.startswith(b'%PDF-')
            d=pymupdf.open(stream=b,filetype='pdf')
            assert 550<=len(d)<=800
            text=' '.join(d[i].get_text() for i in range(min(30,len(d)))).lower()
            assert 'dobson' in text and '1878' in text and 'chiroptera' in text
            z.update(status='PDF_VERIFIED',bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),pages=len(d))
            doc=d;(OUT/'dobson_1878.pdf').write_bytes(b);break
        except Exception as e:z.update(status='STOP',error=type(e).__name__+': '+str(e)[:250])
    if doc is None:raise RuntimeError('no verified public PDF')
    texts=[p.get_text(sort=True) for p in doc]
    # A numbered taxon heading is stronger than a mention or index entry.
    head=re.compile(r'(?im)^\s*\d{1,3}\.\s+(?:Rhinolophus|Phyllorhina|Hipposideros|Nycteris|Vespertilio|Vesperugo|Scotophilus|Nycticeius|Nyctinomus|Molossus|Dysopes|Pipistrellus|Miniopterus|Eptesicus|Tadarida|Chalinolobus)\s+[^\n]{2,55}')
    all_hits=[]
    for key,pattern in TARGETS.items():
        rows=[]
        for i,t in enumerate(texts):
            if not re.search(r'\b(?:'+pattern+r')\b',t,re.I):continue
            heads=[m.group(0).strip() for m in head.finditer(t) if re.search(r'\b(?:'+pattern+r')\b',m.group(0),re.I)]
            # Record candidate context, retain index-only separately.
            mentions=[x.strip()[:150] for x in t.splitlines() if re.search(r'\b(?:'+pattern+r')\b',x,re.I)]
            if i<40 or len(t)<200:continue
            pair=' '.join(texts[i:i+2]).lower()
            has_digit=bool(re.search(r'(?:third|3rd|middle)\s+finger|fifth\s+finger|metacarp',pair))
            rows.append({'pdf_page_1based':i+1,'headings':heads,'mentions':mentions[:5],'digit_context_in_page_or_next':has_digit})
        R.setdefault('target_hits',{})[key]=rows
        for x in rows:
            if x['headings'] and x['digit_context_in_page_or_next']:all_hits.append(x['pdf_page_1based'])
    R['candidate_heading_pages']=sorted(set(all_hits))
    selected=sorted({j for i in all_hits for j in (i,i+1) if 1<=j<=len(doc)})
    assert len(selected)<=80
    for i in selected:
        p=doc[i-1]
        (OUT/f'page_{i}.txt').write_text(texts[i-1])
        (OUT/f'page_{i}.png').write_bytes(p.get_pixmap(matrix=pymupdf.Matrix(1.4,1.4),colorspace=pymupdf.csGRAY).tobytes('png'))
    R['rendered_pages']=selected
    R['status']='CANDIDATE_PAGES_READY'
except Exception as e:R.update(status='SOURCE_OR_SCHEMA_STOP',error=type(e).__name__+': '+str(e)[:350])
save()
if R['status']=='CANDIDATE_PAGES_READY':
    for i in R['rendered_pages']:
        print('CAT_PAGE '+json.dumps({'page':i,'text':texts[i-1]},ensure_ascii=False),flush=True)

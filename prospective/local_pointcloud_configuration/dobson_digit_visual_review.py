"""Visual source review, no OCR or model fit."""
from pathlib import Path
import base64,hashlib,json,pymupdf
p=Path('prior/dobson_1878.pdf')
assert hashlib.sha256(p.read_bytes()).hexdigest()=='fa994eef25325c08e3acda7f5f853d68ae9c38c97cea0a631da215640f899177'
d=pymupdf.open(p)
out=Path('dobson_review_output');out.mkdir(exist_ok=True)
for i in [163,178,210,243,305,307,345,472]:
    pg=d[i-1]
    # Focus on printed measurement paragraphs. Whole page artifact also available from first intake.
    hits=pg.search_for('Length')
    clip=None
    if hits:
        h=hits[0]
        if i==210: # include both historical Nycteris descriptions and provenance
            clip=pymupdf.Rect(0,max(0,h.y0-8),pg.rect.width,min(pg.rect.height,h.y0+pg.rect.height*.69))
        else:
            clip=pymupdf.Rect(0,max(0,h.y0-12),pg.rect.width,min(pg.rect.height,h.y0+pg.rect.height*.30))
    if clip is None:clip=pg.rect
    b=pg.get_pixmap(matrix=pymupdf.Matrix(1.8,1.8),clip=clip,colorspace=pymupdf.csGRAY).tobytes('png')
    (out/f'page_{i}_review.png').write_bytes(b)
    s=base64.b64encode(b).decode()
    for k in range(0,len(s),8000):print(f'DOBSON_IMAGE {i} {k//8000} {s[k:k+8000]}',flush=True)
    print('REVIEW_RECEIPT '+json.dumps({'page':i,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'crop':list(clip)}),flush=True)

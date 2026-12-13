"""Render numeric table pages for visual readback, without OCR."""
from pathlib import Path
import hashlib,json,base64
import pymupdf
p=Path('prior/aldridge_1987.pdf')
assert hashlib.sha256(p.read_bytes()).hexdigest()=='e021ba879ff1085615ab1c6127e44a3c7179a18d57bc0da78aaf0039149c83f7'
d=pymupdf.open(p)
out=Path('aldridge_review_output');out.mkdir(exist_ok=True)
for i in [3,10]:
    pg=d[i]
    # Whole page, grayscale, no OCR; retain table context.
    px=pg.get_pixmap(matrix=pymupdf.Matrix(1.6,1.6),colorspace=pymupdf.csGRAY)
    b=px.tobytes('png')
    (out/('page_'+str(i+1)+'.png')).write_bytes(b)
    t=pg.get_text(sort=True)
    (out/('page_'+str(i+1)+'.txt')).write_text(t)
    # Only table page images and bounded excerpts for verification, no redistribution of full PDF.
    enc=base64.b64encode(b).decode()
    for k in range(0,len(enc),8000):
        print(f'REVIEW_IMAGE {i+1} {k//8000} {enc[k:k+8000]}',flush=True)
    print('REVIEW_TEXT '+json.dumps({'page':i+1,'text':t[:6500]},ensure_ascii=False),flush=True)

"""Download original source files; audit exact bytes; no source PDF redistribution."""
import hashlib, urllib.request, subprocess, pathlib
P=pathlib.Path(__file__).parent
I=P/'inputs'
links={
'bhutan.pdf':'https://media.rufford.org/media/project_reports/Journal%20of%20Threatened%20Taxa%2C%2026%20January%202020%2C%20Vol.%2012%2C%20No.%201%2C%20P%2015114-15128.pdf',
'bosnia.pdf':'https://www.centarzakrs.ba/bh/images/stories/downloads/Hypsugo-2-2016.pdf',
'himalaya.pdf':'https://images.assettype.com/ncfindia/2025-12-12/vimqd46c/Saikia_etal2025_WesternHimalayanBats_compressed.pdf',
'india.pdf':'https://images.assettype.com/ncfindia/2025-12-12/c8ybut2b/Saikia_etal2025_data_deficient_species.pdf',
'nepal.pdf':'https://media.rufford.org/media/project_reports/55.06.09%20Progress%20Report%20III.pdf',
'mammal_actv_sel.csv':'https://raw.githubusercontent.com/jvigues/mammals-forest-layers/9d67e0d3ae222af51c9d7d3a90a12749033c757b/data/mammal_actv_sel.csv',
}
for line in (P/'sources.sha256').read_text().splitlines():
 h,f=line.split()
 file=I/f
 if not file.exists():
  file.write_bytes(urllib.request.urlopen(urllib.request.Request(links[f],headers={'User-Agent':'Mozilla/5.0'}),timeout=90).read())
 if hashlib.sha256(file.read_bytes()).hexdigest()!=h: raise ValueError(f'Source checksum mismatch: {f}')
subprocess.run(['pdftotext','-layout',str(I/'bhutan.pdf'),str(I/'bhutan.txt')],check=True)

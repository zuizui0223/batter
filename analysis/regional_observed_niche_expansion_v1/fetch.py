"""Download exact source files, verify byte digest. No use of unverified substitutes."""
from pathlib import Path
import hashlib, requests, time
D=Path('inputs');D.mkdir(exist_ok=True)
ROOT='https://raw.githubusercontent.com/smorales-mpgranch/MPG-Ranch-Bat-Diet-Study-2026/a8ec351797b522fa715976412b30d83aef975f01/'
U={
'Plecotus.csv':'https://zenodo.org/records/5076026/files/Metabarcoding_sequences_with_sampling_information_and_taxonomic_ID.csv?download=1',
'Carollia.txt':'https://zenodo.org/records/7126170/files/WingMorph.txt?download=1',
'molossus_s6.csv':'https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0150780.s006&type=supplementary',
'noctule_s1.csv':'https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0167027.s001&type=supplementary',
'spatial_supp.zip':'https://mdpi-res.com/d_attachment/animals/animals-11-03460/article_deploy/animals-11-03460-s001.zip',
'nouragues_bats.csv':'https://zenodo.org/records/4265167/files/Bats.csv?download=1',
}
for f in ['metadata_bats.csv','otu_table.csv','tax_table.csv','sample_list.csv','2026_MPG_Bat_Diet.Rmd','README.md','LICENSE']:
    U['montana_'+f]=ROOT+f
want={}
for line in Path('INPUT_SHA256SUMS').read_text().splitlines():
    sha,f=line.split(maxsplit=1);want[Path(f).name]=sha
assert set(U)==set(want)
for f,url in U.items():
    dest=D/f
    if dest.exists() and hashlib.sha256(dest.read_bytes()).hexdigest()==want[f]:continue
    last=None
    for _ in range(3):
        try:
            r=requests.get(url,timeout=60);r.raise_for_status()
            assert hashlib.sha256(r.content).hexdigest()==want[f],f'byte checksum changed: {f}'
            dest.write_bytes(r.content);break
        except Exception as e:
            last=e;time.sleep(1)
    else:raise RuntimeError(f'Cannot recover exact {f}: {last}')
print('PASS exact public source receipts')

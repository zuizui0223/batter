"""Scan every unique non-image blob on all branches for species x layer data.
Output: /home/claude/scan/deep_hits.tsv (one row per blob or archive member that looks like it holds bat species x layer values)."""
import subprocess, sys, re, io, gzip, zipfile, base64, json, sqlite3, collections, tempfile, os
import pandas as pd

rows = [l.rstrip('\n').split('\t') for l in open('/tmp/alltree2.tsv')]
paths = collections.defaultdict(list)
for oid, path, br in rows:
    paths[oid].append((path, br))
SKIP = re.compile(r'\.(png|jpg|jpeg|pdf|svg|gif|tif|nc|yml|yaml|toml|gitignore|gitattributes|sha256|template|log|sh|html)$', re.I)

# bat genera from the integrated DB taxon table and trait tables
c = sqlite3.connect('/home/claude/idb/integrated_v2.sqlite')
keys = set(pd.read_sql('select distinct concept_key k from int_layer_obs where concept_key is not null', c).k)
keys |= set(pd.read_sql('select distinct concept_key k from int_trait where concept_key is not null', c).k)
keys |= set(pd.read_sql('select distinct taxon_key k from int_taxon where taxon_key is not null', c).k)
GEN = sorted({k.split('_')[0] for k in keys if '_' in k and len(k.split('_')[0]) > 3})
gen_re = '|'.join(GEN)
BIN = re.compile(r'\b(' + gen_re + r')[ _]([a-z]{3,})\b', re.I)
LAYER = re.compile(r'understor|canopy|subcanopy|sub-canopy|sotobosque|dosel|subdosel|sub-bosque|dossel|ground|\blower\b|\bupper\b|stratum|strata|\bheight|\blayer', re.I)
NUM = re.compile(r'(?<![\w.])\d{1,5}(?![\w.])')

def scan_text(t):
    t = t[:3_000_000]
    b = {f'{m.group(1).lower()}_{m.group(2).lower()}' for m in BIN.finditer(t)}
    b = {x for x in b if x.split('_')[1] not in ('sp', 'spp', 'and', 'the', 'were', 'was', 'with', 'from', 'are')}
    lay = len(LAYER.findall(t))
    nums = len(NUM.findall(t))
    return b, lay, nums

def members(name, data):
    """yield (member_name, text) for archives, else (name, text)"""
    low = name.lower()
    try:
        if low.endswith('.gz'):
            data = gzip.decompress(data); low = low[:-3]; name = name[:-3]
        if low.endswith('.b64'):
            data = base64.b64decode(data); low = low[:-4]; name = name[:-4]
        if data[:2] == b'PK':
            z = zipfile.ZipFile(io.BytesIO(data))
            for n in z.namelist():
                if n.endswith('/'): continue
                yield from members(f'{name}!{n}', z.read(n))
            return
        if data[:16] == b'SQLite format 3\x00':
            with tempfile.NamedTemporaryFile(suffix='.sqlite', delete=False) as f:
                f.write(data); fn = f.name
            cc = sqlite3.connect(fn)
            for (tb,) in cc.execute("select name from sqlite_master where type='table'"):
                try:
                    d = pd.read_sql(f'select * from "{tb}" limit 20000', cc)
                    yield f'{name}!{tb}', d.to_csv(index=False)
                except Exception:
                    pass
            cc.close(); os.unlink(fn)
            return
        if low.endswith('.npz'):
            return
        yield name, data.decode('utf-8', 'replace')
    except Exception as e:
        yield name + '!ERROR', ''

p = subprocess.Popen(['git', '-C', '/home/claude/batter', 'cat-file', '--batch'], stdin=subprocess.PIPE, stdout=subprocess.PIPE)
out = []
done = 0
for oid, pl in paths.items():
    path, br = pl[0]
    if SKIP.search(path):
        continue
    p.stdin.write((oid + '\n').encode()); p.stdin.flush()
    hdr = p.stdout.readline().split()
    if len(hdr) < 3 or hdr[1] == b'missing':
        continue
    n = int(hdr[2]); data = p.stdout.read(n); p.stdout.read(1)
    for mname, text in members(path, data):
        b, lay, nums = scan_text(text)
        if len(b) >= 3 and lay >= 2 and nums >= 6:
            out.append(dict(oid=oid, path=mname, branch=br, n_paths=len(pl), size=n, binomials=len(b), layer_words=lay, numbers=nums,
                            species=';'.join(sorted(b))[:4000]))
    done += 1
    if done % 2000 == 0:
        print(done, len(out), file=sys.stderr)
pd.DataFrame(out).to_csv('/home/claude/scan/deep_hits.tsv', sep='\t', index=False)
print('scanned', done, 'hits', len(out))

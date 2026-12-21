"""Structured pass: every tabular object in the repo (csv/tsv incl. gz, b64, zip and sqlite members, JSON record lists)
is parsed; a table qualifies when it has a species column and layer-resolved numbers (layer-named numeric columns,
or a layer column + numeric column). Output /home/claude/scan/layer_tables.tsv"""
import subprocess, sys, re, io, gzip, zipfile, base64, json, sqlite3, collections, tempfile, os, hashlib
import pandas as pd
sys.path.insert(0, '/home/claude/scan')
rows = [l.rstrip('\n').split('\t') for l in open('/tmp/alltree2.tsv')]
paths = collections.defaultdict(list)
for oid, path, br in rows:
    paths[oid].append((path, br))
TAB = re.compile(r'\.(csv|tsv|csv\.gz|tsv\.gz|json|json\.gz|b64|zip|sqlite|jsonl|xlsx)$', re.I)
LAYW = re.compile(r'(understor|canopy|subcanopy|sotobosque|dosel|ground|lower|upper|stratum|strata|layer|low$|^low|high$|^high|^u$|^l$|mid|height|treetop|above|below|mast|_hi$|_lo$|^h\d|sc$|um$|lm$)', re.I)
BINV = re.compile(r'^[A-Z]?[a-z]+[ _][a-z]{3,}', re.I)
SPCOL = re.compile(r'(species|taxon|sp$|^sp_|binomial|scientific|bat$|^name|label|key$)', re.I)
LAYVAL = re.compile(r'^(understor\w*|canopy|subcanopy|sub-canopy|ground|lower|upper|low|high|mid\w*|middle|dosel|sotobosque|above|below|treetop|u|l|um|lm|sc)$', re.I)

def tables(name, data):
    low = name.lower()
    try:
        if low.endswith('.gz'):
            data = gzip.decompress(data); name = name[:-3]; low = low[:-3]
        if low.endswith('.b64'):
            data = base64.b64decode(data); name = name[:-4]; low = low[:-4]
        if data[:2] == b'PK' and not low.endswith('.xlsx'):
            z = zipfile.ZipFile(io.BytesIO(data))
            for n in z.namelist():
                if not n.endswith('/'):
                    yield from tables(f'{name}!{n}', z.read(n))
            return
        if low.endswith('.xlsx') or (data[:2] == b'PK'):
            x = pd.read_excel(io.BytesIO(data), sheet_name=None)
            for sh, d in x.items():
                yield f'{name}!{sh}', d
            return
        if data[:16] == b'SQLite format 3\x00':
            with tempfile.NamedTemporaryFile(suffix='.sqlite', delete=False) as f:
                f.write(data); fn = f.name
            cc = sqlite3.connect(fn)
            for (tb,) in cc.execute("select name from sqlite_master where type in ('table','view')"):
                try:
                    yield f'{name}!{tb}', pd.read_sql(f'select * from "{tb}" limit 50000', cc)
                except Exception:
                    pass
            cc.close(); os.unlink(fn); return
        if low.endswith('.json') or low.endswith('.jsonl'):
            txt = data.decode('utf-8', 'replace')
            objs = []
            try:
                objs = [json.loads(txt)]
            except Exception:
                objs = [json.loads(l) for l in txt.splitlines() if l.strip().startswith('{')][:50000]
                objs = [objs]
            def walk(o, pth):
                if isinstance(o, list) and len(o) >= 3 and all(isinstance(e, dict) for e in o[:20]):
                    yield pth, pd.DataFrame(o[:50000])
                elif isinstance(o, dict):
                    for k, v in list(o.items())[:2000]:
                        yield from walk(v, f'{pth}.{k}')
                elif isinstance(o, list):
                    for i, v in enumerate(o[:200]):
                        yield from walk(v, f'{pth}[{i}]')
            for o in objs:
                for pth, d in walk(o, ''):
                    yield f'{name}#{pth}', d
            return
        if low.endswith('.csv') or low.endswith('.tsv') or low.endswith('.txt'):
            sep = '\t' if low.endswith('.tsv') else ','
            yield name, pd.read_csv(io.BytesIO(data), sep=sep, low_memory=False, on_bad_lines='skip')
    except Exception:
        return

def qualifies(d):
    if d is None or len(d) < 3 or d.shape[1] < 2:
        return None
    d = d.copy(); d.columns = [str(x) for x in d.columns]
    spcols = []
    for col in d.columns:
        v = d[col].dropna().astype(str).head(200)
        if len(v) and v.str.match(BINV).mean() > 0.6 and v.str.contains(r'[ _]').mean() > 0.6:
            spcols.append(col)
    if not spcols:
        return None
    num = [col for col in d.columns if pd.api.types.is_numeric_dtype(d[col])]
    laynum = [col for col in num if LAYW.search(col)]
    laycol = [col for col in d.columns if d[col].dtype == object and d[col].dropna().astype(str).str.match(LAYVAL).mean() > 0.8 and d[col].nunique() >= 2]
    if len(laynum) >= 2 or (laycol and num):
        sp = spcols[0]
        species = sorted(set(d[sp].dropna().astype(str).str.lower().str.replace(' ', '_').str.extract(r'^([a-z]+_[a-z]+)')[0].dropna()))
        return dict(species_col=sp, layer_numeric_cols=';'.join(laynum[:12]), layer_col=';'.join(laycol[:3]), n_rows=len(d), n_species=len(species),
                    species=';'.join(species)[:3000], columns=';'.join(d.columns[:40])[:600])
    return None

p = subprocess.Popen(['git', '-C', '/home/claude/batter', 'cat-file', '--batch'], stdin=subprocess.PIPE, stdout=subprocess.PIPE)
out, seen_hash = [], {}
for oid, pl in paths.items():
    path, br = pl[0]
    if not TAB.search(path):
        continue
    p.stdin.write((oid + '\n').encode()); p.stdin.flush()
    hdr = p.stdout.readline().split()
    if len(hdr) < 3 or hdr[1] == b'missing':
        continue
    n = int(hdr[2]); data = p.stdout.read(n); p.stdout.read(1)
    for tname, d in tables(path, data):
        r = qualifies(d)
        if r:
            h = hashlib.sha1(pd.util.hash_pandas_object(d.astype(str), index=False).values.tobytes()).hexdigest()
            r.update(oid=oid, table=tname, branch=br, n_paths=len(pl), content_hash=h, dup_of=seen_hash.get(h))
            seen_hash.setdefault(h, tname)
            out.append(r)
pd.DataFrame(out).to_csv('/home/claude/scan/layer_tables.tsv', sep='\t', index=False)
print('layer tables', len(out), 'unique contents', len(seen_hash))

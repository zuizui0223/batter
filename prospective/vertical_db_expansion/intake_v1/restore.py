"""Rebuild expanded SQLite from original frozen archive + committed additive delta."""
import argparse,base64,gzip,hashlib,json,sqlite3,zipfile
from pathlib import Path
p=Path(__file__).parent
a=argparse.ArgumentParser();a.add_argument('frozen_zip',type=Path);a.add_argument('output',type=Path);a=a.parse_args()
assert not a.output.exists(),'refuse overwrite'
assert hashlib.sha256(a.frozen_zip.read_bytes()).hexdigest()=='41092c1894087935411b2d6e588acee608687cc80ae92c0ee10358c5f3938bd2'
m=json.loads((p/'delta_manifest.json').read_text())
b=base64.b64decode(''.join((p/f'delta_{i:02}.b64').read_text() for i in range(m['parts'])),validate=True)
assert hashlib.sha256(b).hexdigest()==m['gzip_sha256']
sql=gzip.decompress(b);assert hashlib.sha256(sql).hexdigest()==m['sql_sha256']
with zipfile.ZipFile(a.frozen_zip) as z: raw=z.read('BatVerticalDB_v0.9_design.sqlite')
a.output.write_bytes(raw)
c=sqlite3.connect(a.output);o=sqlite3.connect(':memory:');o.deserialize(raw)
c.executescript(sql.decode())
tables=[t for t, in o.execute("SELECT name FROM sqlite_master WHERE type='table'")]
for t in tables:assert list(c.execute(f'SELECT * FROM "{t}"'))==list(o.execute(f'SELECT * FROM "{t}"'))
assert c.execute('PRAGMA integrity_check').fetchone()[0]=='ok'
assert c.execute('SELECT count(*) FROM exp_candidate_screen').fetchone()[0]==660
summary=json.loads((p/'integration_result.json').read_text())
for r in summary['registry']:assert c.execute('SELECT count(*) FROM "'+r['table_name']+'"').fetchone()[0]==r['rows']
print('RESTORE PASS; unchanged frozen tables',len(tables),'additive tables',len(m['tables']))

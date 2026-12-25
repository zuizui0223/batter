"""python3 to_sqlite.py [出力ファイル] : tables/*.csv.gz を1つの SQLite にまとめる（標準ライブラリだけで動く）"""
import csv,gzip,io,json,sqlite3,sys
from pathlib import Path
here=Path(__file__).resolve().parent; out=Path(sys.argv[1] if len(sys.argv)>1 else here/'BatVerticalDB.sqlite'); out.unlink(missing_ok=True)
schema=json.loads((here/'schema.json').read_text(encoding='utf-8')); csv.field_size_limit(10**9); d=sqlite3.connect(out)
def cast(v,t):
    if v=='': return None
    if t=='INTEGER': return int(float(v))
    if t=='REAL': return float(v)
    return v
for t,s in schema.items():
    d.execute(f'create table "{t}" ('+','.join(f'"{c}" {k}' for c,k in s['columns'])+')')
    with gzip.open(here/'tables'/f'{t}.csv.gz','rt',encoding='utf-8',newline='') as f:
        r=csv.reader(f); head=next(r); assert head==[c for c,_ in s['columns']],t; kinds=[k for _,k in s['columns']]
        d.executemany(f'insert into "{t}" values ('+','.join('?'*len(head))+')',([cast(v,k) for v,k in zip(row,kinds)] for row in r))
    n=d.execute(f'select count(*) from "{t}"').fetchone()[0]; assert n==s['rows'],(t,n,s['rows'])
    if any(c=='accepted_key' for c,_ in s['columns']): d.execute(f'create index "ix_{t}" on "{t}"(accepted_key)')
d.commit(); assert d.execute('pragma integrity_check').fetchone()[0]=='ok'; print(out,sum(s['rows'] for s in schema.values()),'rows',len(schema),'tables')

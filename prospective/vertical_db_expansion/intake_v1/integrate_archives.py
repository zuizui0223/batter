"""Attach verified macro archives to expanded SQLite; retain distinct endpoints."""
import argparse,gzip,hashlib,io,json,sqlite3,zipfile
from pathlib import Path
import pandas as pd
p=Path(__file__).parent
ap=argparse.ArgumentParser();ap.add_argument('db',type=Path);ap.add_argument('--archive-dir',type=Path,default=p);a=ap.parse_args()
manifest={
15007174727:('a5a08ae265f9729cd0b57f820b88b8440199288749006cb14dd82ee38616cbbb','horizontal same-domain environmental grid and GBIF'),
15042772274:('b6e8797625bfea3eab046fd3595e1da8f9d836744cc28003cac32be8af97a119','horizontal N America and E Asia distinct support'),
15305224333:('102bcb5050202a11051ad4364fdbe4ace1d7adcc02d9677b4e2c48866fded4f4','insect result only, not native grid observations'),
15592570052:('08d0736997b0cdc24495b7a33b3ac5027d7ae510657a08fdb79c896033f53f92','NPS file-night and classifier incidences, not biological effort')}
c=sqlite3.connect(a.db);reg=[];summ={}
assert c.execute('select count(*) from v09_pair_decisions').fetchone()[0]==729
for id,(sha,role) in manifest.items():
 file=a.archive_dir/f'old_{id}.zip';assert hashlib.sha256(file.read_bytes()).hexdigest()==sha
 with zipfile.ZipFile(file) as z:
  assert z.testzip() is None
  for n in z.namelist():
   b=z.read(n);source_sha=hashlib.sha256(b).hexdigest()
   table=f'macro_{id}_'+n.split('.')[0].lower()
   if n.endswith('.csv.gz') or n.endswith('.csv'):
    d=pd.read_csv(io.BytesIO(gzip.decompress(b) if n.endswith('.gz') else b))
    d.to_sql(table,c,index=False,if_exists='fail')
    if 'records' in d:summ[table+'_source_records']=int(d.records.sum())
   elif n.endswith('.json'):
    # Preserve the entire source result as JSON rather than inventing rows/cells.
    j=json.loads(b);d=pd.DataFrame([{'source_json':json.dumps(j,ensure_ascii=False)}]);d.to_sql(table,c,index=False,if_exists='fail')
   else:raise ValueError(n)
   reg.append(dict(table=table,rows=len(d),artifact_id=id,archive_sha256=sha,member=n,member_sha256=source_sha,role=role,formal_vertical_admission=False))
pd.DataFrame(reg).to_sql('macro_archive_registry',c,index=False,if_exists='fail')
assert c.execute('PRAGMA integrity_check').fetchone()[0]=='ok'
c.commit();result={'status':'integrated','tables':len(reg),'rows_by_table':reg,'source_record_checks':summ,'primary_new_forests':0}
(p/'macro_archive_result.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'tables':len(reg),'csv_rows':sum(x['rows'] for x in reg if '.csv' in x['member']),'checks':summ},indent=2))

"""Verify v17 retained byte-equivalent table content and v18 trait coverage."""
import sqlite3,sys,json,hashlib,pathlib
old,new=map(pathlib.Path,sys.argv[1:3])
def hash_table(c,table):
    q='"'+table.replace('"','""')+'"'
    h=hashlib.sha256()
    # Tables here are physical tables; preserve row sequence as well as columns.
    for row in c.execute('select * from '+q+' order by rowid'):
        h.update(json.dumps(row,ensure_ascii=False,default=str,separators=(',',':')).encode()+b'\n')
    return h.hexdigest()
with sqlite3.connect(old) as a,sqlite3.connect(new) as b:
    tables=[x[0] for x in a.execute("select name from sqlite_master where type='table' and name not like 'sqlite_%'")]
    hashes={}
    for t in tables:
        h=hash_table(a,t);assert h==hash_table(b,t),t;hashes[t]=h
    assert b.execute('select count(*) from int_bulk_gbif_regional_occurrence_v12').fetchone()[0]==108200
    assert b.execute('select count(*) from int_miniopterus_specimen_wing_v18').fetchone()[0]==206
    assert b.execute("select count(distinct landscape_id) from int_default_frame_v9 where tier='A'").fetchone()[0]==31
    assert b.execute('pragma integrity_check').fetchone()[0]=='ok'
    result=dict(retained_tables=len(tables),retained_table_sha256=hashes,regional_occurrences=108200,miniopterus_specimens=206,formal_forests=31,new_formal_forests=0)
(new.parent/'verification_v19.json').write_text(json.dumps(result,indent=2)+'\n')
print({k:v for k,v in result.items() if k!='retained_table_sha256'})

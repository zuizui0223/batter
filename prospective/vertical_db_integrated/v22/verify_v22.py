import hashlib,json,pathlib,sqlite3,sys
a,b=map(pathlib.Path,sys.argv[1:3])
def digest(c,t):
    q='"'+t.replace('"','""')+'"'
    h=hashlib.sha256()
    for row in c.execute('select * from '+q+' order by rowid'):
        h.update(json.dumps(row,ensure_ascii=False,separators=(',',':'),default=str).encode()+b'\n')
    return h.hexdigest()
with sqlite3.connect(a) as c,sqlite3.connect(b) as d:
    catalog=dict(c.execute("select name,sql from sqlite_master where type='table' and name not like 'sqlite_%'"))
    other=dict(d.execute("select name,sql from sqlite_master where type='table' and name not like 'sqlite_%'"))
    hashes={}
    for t in catalog:
        assert catalog[t]==other[t]
        h=digest(c,t);assert h==digest(d,t),t;hashes[t]=h
    assert d.execute('pragma integrity_check').fetchone()[0]=='ok'
    assert d.execute("select count(distinct landscape_id) from int_default_frame_v9 where tier='A'").fetchone()[0]==31
    assert d.execute("select count(*) from int_new_forest_observations_v22").fetchone()[0]==48
    assert d.execute("select count(distinct landscape) from int_forest_rank_targets_v22").fetchone()[0]==8
    assert d.execute("select count(*) from int_meta_bat_sites_v22").fetchone()[0]==26
r=dict(retained_tables=len(catalog),new_tables=sorted(set(other)-set(catalog)),sha256=hashes)
(b.parent/'verification_v22.json').write_text(json.dumps(r,indent=2)+'\n')
print({k:v for k,v in r.items() if k!='sha256'})

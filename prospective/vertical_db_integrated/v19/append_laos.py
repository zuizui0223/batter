"""Original source aggregated capture-height observations; unpaired, never formal Tier A."""
import sys,pathlib,sqlite3,json
import pandas as pd
db=pathlib.Path(sys.argv[1]); root=pathlib.Path(__file__).parent
p=pd.read_csv(root/'laos_capture_height.csv')
assert len(p)==17 and p.taxon_original.nunique()==13
assert p.height_lo_m.le(p.height_hi_m).all() and p['count'].gt(0).all()
p['source']='Robinson & Webber (2000), Nat. Hist. Bull. Siam Soc. 48:21–45'
p['url']='https://www.thaiscience.info/Journals/Article/NHB/10439377.pdf'
p['country']='LA';p['landscape']='Khammouan_Limestone';p['period']='1998–1999'
p['effort_status']='not reported by height';p['admission']='auxiliary_unpaired_height_not_formal'
with sqlite3.connect(db) as c:
    assert not c.execute("select 1 from sqlite_master where name='int_laos_capture_height_v19'").fetchone()
    p.to_sql('int_laos_capture_height_v19',c,index=False,if_exists='fail')
    assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
    assert c.execute("select count(distinct landscape_id) from int_default_frame_v9 where tier='A'").fetchone()[0]==31
result={'rows':len(p),'source_taxa':p.taxon_original.nunique(),'reported_captures':int(p['count'].sum()),'formal_forests_added':0,'reason':'pooled height ranges, no layer-specific effort or complete species x layer counts; source taxonomy unchanged'}
(db.parent/'laos_result_v19.json').write_text(json.dumps(result,indent=2)+'\n')
print(result)

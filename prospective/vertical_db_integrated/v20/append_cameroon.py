"""Source-native Grunwald et al. 2024; no imputed layer allocation."""
import json,sqlite3,sys,pathlib,pandas as pd
path=pathlib.Path(sys.argv[1]);root=pathlib.Path(__file__).parent
tables={'table2':'cameroon_table2.csv','net_observations':'cameroon_net_observations.csv','camps':'cameroon_camps.csv'}
with sqlite3.connect(path) as c:
    capture=pd.read_csv(root/tables['table2']);net=pd.read_csv(root/tables['net_observations']);camp=pd.read_csv(root/tables['camps'])
    assert len(capture)==36 and capture.captures.sum()==243
    assert net.number.sum()==15 and net.taxon_original.nunique()==9
    assert set(net.taxon_original)<=set(capture.taxon_original)
    for name,data in [('table2',capture),('net_observations',net),('camps',camp)]:
        data['doi']='10.3161/15081109ACC2024.26.2.011'
        data['admission']='auxiliary; source-native; not paired stratum counts'
        data.to_sql('int_mbam_'+name+'_v20',c,index=False,if_exists='fail')
    assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
    assert c.execute("select count(distinct landscape_id) from int_default_frame_v9 where tier='A'").fetchone()[0]==31
r={'source_taxa':36,'printed_table_captures':243,'text_total':253,'discrepancy':10,'forearm_measurements_reported':int(capture.forearm_n.sum()),'partial_net_context_captures':int(net.number.sum()),'partial_net_context_taxa':int(net.taxon_original.nunique()),'camp_years':len(camp),'formal_new_forests':0,'reason':'mixed gear; incomplete species-by-layer counts; printed table total differs from prose; no complete layer-wise effort'}
(path.parent/'cameroon_result_v20.json').write_text(json.dumps(r,indent=2)+'\n');print(r)

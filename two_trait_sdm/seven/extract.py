from nc import *
import sqlite3,json
db=sqlite3.connect("file:"+sys.argv[2]+"?mode=ro",uri=True)
a=pd.read_sql("select landscape_id f,grid_row r,grid_col c,pavd_profile from forest_environment_sources where source='gedi'",db)
P=read('PAVD')
r,c=read('row'),read('col')
assert np.all(read('height_bounds_m')==np.c_[np.arange(0,35,5),np.arange(5,40,5)])
for x in a.itertuples():
 i=np.where((r==x.r)&(c==x.c))[0]
 if len(i):assert np.array_equal(P[i[0]],json.loads(x.pavd_profile)[:7])
 a.loc[x.Index,'cell']=i[0] if len(i) else -1
pd.concat([a.drop(columns='pavd_profile'),pd.DataFrame([json.loads(v)[:7] for v in a.pavd_profile],columns=['p'+str(i) for i in range(7)])],axis=1).to_csv('forests.csv',index=False)
g=pd.read_sql("""select landscape_id f,coalesce(current_key,o.concept_key) as key,layer_rank z,count n from int_layer_obs o left join int_species_current using(concept_key) where source_id in ('A2:salto_three_layers','A2:southern_three_layers:Paranapiacaba')""",db)
g=g[g.key.isin(pd.read_csv('../capture.csv').key)]
g.pivot(index=['f','key'],columns='z',values='n').to_csv('triples.csv')
np.savez_compressed('pavd.npz',P=P.astype('f4'),rc=np.c_[r,c].astype('i4'))
eff=pd.read_sql("""select landscape_id f,panel_id p, min(effort) r, max(effort) high from int_default_frame_v9 where tier='A' and method='capture' and layer_rank=1 group by 1,2""",db)
a=pd.read_csv('../capture.csv')[['f','p','key','total','q','digit','band']].merge(a[['f']],on='f').merge(eff,on=['f','p'])
assert (a.r==a.high).all()
a.drop(columns='high').to_csv('input.csv',index=False)

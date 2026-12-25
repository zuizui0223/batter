"""Writes inputs/cells.csv from the local v9 database (read-only)."""
import sqlite3,sys,pandas as pd
db=sqlite3.connect(f'file:{sys.argv[1]}?mode=ro',uri=True)
b=pd.read_sql("select source_id,landscape_id,panel_id,layer_native,taxon_original,concept_key,count,effort from int_layer_obs where source_id like 'A+:erasmy_%' or source_id in('A2:belarus_matched_nights','A2:aargau_gap_ground','A:acoustic_Aargau')",db)
b=b[b.concept_key.notna()].copy(); r=[]
for _,x in b.iterrows():
    if x.landscape_id=='Aargau':
        st,h={'gap_low':('gap','low'),'lower':('closed','low'),'upper':('closed','high')}[x.layer_native]; plot,eff='pooled',1.0
    else:
        plot='E1' if x.source_id.startswith('A2') else x.source_id.split('_')[-1]; st='gap' if 'gap' in x.panel_id else 'closed'; h=x.layer_native; eff=7.0 if plot=='E1' else x.effort
    r.append((('Aargau' if x.landscape_id=='Aargau' else 'Belarus'),plot,st,h,x.concept_key,x['count'],eff))
c=pd.DataFrame(r,columns='forest plot structure height taxon_key count nights'.split()); c['taxon_key']=c.taxon_key.replace({'cnephaeus_nilssonii':'eptesicus_nilssonii','cnephaeus_serotinus':'eptesicus_serotinus'})
# E1 is stored one row per night (7 nights); sum them
c=c.groupby(['forest','plot','structure','height','taxon_key'],as_index=False).agg(count=('count','sum'),nights=('nights','first'),rows=('count','size')); assert set(c[c['plot']=='E1'].rows)=={7} and set(c[c['plot']!='E1'].rows)=={1}; c=c.drop(columns='rows')
assert not c.duplicated(['forest','plot','structure','height','taxon_key']).any() and c.nights.notna().all(); c.to_csv('inputs/cells.csv',index=False); print(c.groupby(['forest','plot','structure','height']).agg(sp=('taxon_key','size'),nights=('nights','first')).unstack().to_string())

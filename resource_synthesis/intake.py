"""Secondary extraction from already source-hashed archive, not new raw measurements."""
from pathlib import Path
import sys,json,base64,gzip
import pandas as pd
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parent/'v27'))
from common import raw,z
import sqlite3
a=json.loads(gzip.decompress(base64.b64decode((p/'CISTRONE_RESULT.json.gz.b64').read_bytes())))
c=a['census']; assert c['plots']==20
bat=[];insect=[];plot=[];stratum=[]
source='https://doi.org/10.1016/j.foreco.2026.124382'
for entry in a['ledger']:
    plot.append(dict(campaign='acoustic_Apennines',forest='Apennines',plot=entry['plot'],stand_basal_area_m2_ha=entry['stand'][0],stand_dbh_cm=entry['stand'][1],stand_tree_height_m=entry['stand'][2],source_url=source,measurement_support='stand level, not local recorder height'))
    for layer in ['ground','canopy']:
        v=entry['insect'][layer]
        assert sum(v['taxa'].values())==v['all']
        stratum.append(dict(campaign='acoustic_Apennines',forest='Apennines',plot=entry['plot'],layer=layer,moth=v['moth'],diptera=v['diptera'],all_insect=v['all'],open_percent=v['open'],trap_height_m=v['trap_height'],trap_count=1,source_url=source))
        for tax,n in v['taxa'].items():
            insect.append(dict(campaign='acoustic_Apennines',forest='Apennines',plot=entry['plot'],layer=layer,taxon_original=tax,count=n,unit='individuals per one source insect trap',source_url=source,source_sha256=a['pins'][0][1]))
        for tax,n in entry['bat'][layer].items():
            bat.append(dict(campaign='acoustic_Apennines',forest='Apennines',plot=entry['plot'],layer=layer,taxon_original=tax,count=n,unit='recorded passes pooled two nights',nominal_nights=2,actual_effort=None,detector_height_m=None,source_url=source,source_sha256=a['pins'][1][1],taxonomy='literal source label; acoustic groups not split'))
bt=pd.DataFrame(bat); ins=pd.DataFrame(insect)
assert len(bt)==680 and len(ins)==920 and bt['count'].sum()==1301 and ins['count'].sum()==1123
bt.to_csv(p/'cistrone_bat_native.csv',index=False);ins.to_csv(p/'cistrone_insect_native.csv',index=False)
pd.DataFrame(plot).to_csv(p/'cistrone_stand.csv',index=False);pd.DataFrame(stratum).to_csv(p/'cistrone_stratum.csv',index=False)
# Exact check against existing Apennines forest totals, not new forest.
tot=bt.assign(taxon_key=bt.taxon_original.str.lower().str.replace(' ','_')).groupby(['taxon_key','layer'])['count'].sum().unstack().reset_index()
old=raw[raw.landscape_id.eq('Apennines')][['taxon_key','lower_count','upper_count','source_url']]
cmp=old.merge(tot,on='taxon_key',how='outer',indicator=True)
cmp['exact_match']=cmp.lower_count.eq(cmp.ground)&cmp.upper_count.eq(cmp.canopy)
assert len(old)==10 and cmp.exact_match.sum()==10
cmp.to_csv(p/'cistrone_overlap_audit.csv',index=False)
# Historical diet evidence was replicated across recipient forests by an old predictive exercise:
# one source study × bat × food is a single presence record; no inferred absence, date or local link.
h=json.loads((p/'historical_diet_ledger.json').read_text());out=[]
for v in h['profiles']:
    for s in v['profile']:
        for food in s['plants']:
            out.append(dict(study_label=s['id'],bat_key=v['species'],food_label=food,recipient_forest=v['forest'],recipient_condition=v['condition'],study_score=s['score']))
refs=pd.DataFrame(out)
link=refs.groupby(['study_label','bat_key','food_label'],dropna=False).agg(recipient_forests=('recipient_forest',lambda x:';'.join(sorted(set(x)))),recipient_profiles=('recipient_forest','size')).reset_index()
link['presence']=1;link['sampling_date']=None;link['source_doi']=None;link['admission']='literature link; source ID/date/taxon concepts still require verification; recipient forest is not sampling location'
link.to_csv(p/'historical_diet_unique_links.csv',index=False)
refs.to_csv(p/'historical_diet_recipient_crosswalk.csv',index=False)
# Aggregate experimental cells: rounded percentage and denominator, reconstructed successes flagged.
e=json.loads((p/'resource_position_result.json').read_text())
exp=pd.DataFrame(e['result']['rows']);exp['source_doi']=e['input']['doi'];exp['unit']='reported repeated trials';exp['success_status']='integer reconstructed from rounded source percent; individual IDs unavailable';exp['admission']='experiment-only; no forest strata or independent trial inference'
exp.to_csv(p/'resource_position_experiment.csv',index=False)
# Source-native forest profile layers retain zeros and support; no claim of actual flyable gap.
db=sqlite3.connect(':memory:');db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
env=pd.read_sql("select * from forest_environment_sources where source='gedi'",db)
layers=[]
for _,r in env.iterrows():
    profile=json.loads(r.pavd_profile);assert len(profile)==16
    for i,v in enumerate(profile):
        layers.append(dict(forest=r.landscape_id,layer_index=i,pavd_source_native=v,support=r.support,min_count=r.min_count,source_blob=r.source_blob))
pd.DataFrame(layers).to_csv(p/'gedi_native_layers.csv',index=False)
print('Cistrone',len(bt),len(ins),len(plot),len(stratum),'old exact',sum(cmp.exact_match),'unmatched native labels',sum(cmp._merge=='right_only'))
print('Historical',len(refs),'unique links',len(link),'source study labels',link.study_label.nunique(),'bat taxa',link.bat_key.nunique())
print('GEDI layers',len(layers),'experimental cells',len(exp))

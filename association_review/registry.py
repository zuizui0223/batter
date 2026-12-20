"""Export source provenance and existing campaign/view overlap from frozen DB.
Identifiers are archive labels, not proof of distinct independent sampling."""
import sys, sqlite3
from pathlib import Path
import pandas as pd
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parent/'v27'))
from common import raw,z
db=sqlite3.connect(':memory:');db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
def union(x):
    return ';'.join(sorted(set(x.dropna().astype(str))))
keys=['campaign_id','landscape_id','method']
raw['eligible_count_n5']=raw.eval('count_total>=5 and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0')
campaign=raw.groupby(keys,dropna=False).agg(source_urls=('source_url',union),source_locators=('source_locator',union),panels=('panel_id',union),conditions=('condition',union),record_units=('count_unit',union),effort_quality=('effort_quality',union),rows=('pair_id','size'),eligible_n5=('eligible_count_n5','sum'),taxa=('taxon_key','nunique'),unverified_zero_rows=('archive_zero_unverified','sum'),prior_exposure=('prior_analysis_exposure',union)).reset_index()
campaign['independence_status']='unverified; resolve same collection and overlapping representations'
assert campaign.rows.sum()==729
campaign.to_csv(p/'campaign_inventory.csv',index=False)
views=pd.read_sql('select * from representation_registry',db)
views.to_csv(p/'representation_registry.csv',index=False)
sources=pd.read_sql('select * from source_manifest',db)
sources.to_csv(p/'source_manifest.csv',index=False)
print('archive campaign-method-landscape rows',len(campaign),'native representation registrations',len(views),'source manifest rows',len(sources),'eligible n5 before tree filter',campaign.eligible_n5.sum())

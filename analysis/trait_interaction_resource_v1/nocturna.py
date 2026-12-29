"""Aggregate source-native individual counts; do not treat catch as true abundance."""
from pathlib import Path
import pandas as pd,numpy as np,zipfile,hashlib,urllib.request,json
P=Path(__file__).parent;ROOT=P.parents[1];RAW=ROOT.parent/'artifacts/interaction_v1'
url='https://gbif.laji.fi/archive/HR.4511';f=RAW/'nocturna_dwca.zip'
if not f.exists():urllib.request.urlretrieve(url,f)
sha=hashlib.file_digest(open(f,'rb'),'sha256').hexdigest()
assert sha=='3f28e7315a31e96d753c7c3ec64fcfba43c68317cd8e4e5e733bc2e1a32592e2','source changed: audit before rerun'
cols=['occurrenceID','scientificName','taxonRank','individualCount','organismQuantity','organismQuantityType','occurrenceStatus','eventID','eventDate','year','decimalLatitude','decimalLongitude','coordinateUncertaintyInMeters','countryCode']
n=0;period=0;valid=0;parts=[];statuses={};qty_disagreement=0
with zipfile.ZipFile(f) as z:
 for d in pd.read_csv(z.open('occurrence.txt'),sep='\t',usecols=cols,dtype=str,chunksize=100000,quoting=3):
  n+=len(d);d['year']=pd.to_numeric(d.year,errors='coerce');d=d[d.year.between(2010,2019)&d.countryCode.eq('FI')].copy();period+=len(d)
  for k,v in d.occurrenceStatus.fillna('missing').value_counts().items():statuses[k]=statuses.get(k,0)+int(v)
  for k in ['individualCount','organismQuantity','decimalLatitude','decimalLongitude','coordinateUncertaintyInMeters']:d[k]=pd.to_numeric(d[k],errors='coerce')
  qty_disagreement+=int((d.organismQuantity.notna()&d.individualCount.notna()&d.organismQuantity.ne(d.individualCount)).sum())
  # require known location and numeric integer individual count in genuine detected/zero records
  d=d[d.eventID.notna()&d.occurrenceID.notna()&d.eventDate.str.match(r'^\d{4}-\d{2}-\d{2}(?:/\d{4}-\d{2}-\d{2})?$',na=False)&d.decimalLatitude.between(59,70)&d.decimalLongitude.between(19,32)&d.coordinateUncertaintyInMeters.between(0,10000)&d.individualCount.ge(0)&d.individualCount.eq(np.floor(d.individualCount))&d.occurrenceStatus.str.lower().isin(['detected','present','not detected','absent'])].copy()
  d=d[~(d.occurrenceStatus.str.lower().isin(['not detected','absent'])&d.individualCount.gt(0))]
  valid+=len(d);d['prey']=d.scientificName.str.extract(r'^([A-Z][a-z-]+ [a-z][a-z-]+)')[0].str.lower().where(d.taxonRank.str.lower().eq('species'))
  d['site']=d.decimalLongitude.round(4).astype(str)+'_'+d.decimalLatitude.round(4).astype(str)
  d['cell']=np.floor(d.decimalLongitude).astype(int).astype(str)+'_'+np.floor(d.decimalLatitude).astype(int).astype(str)
  parts.append(d[['occurrenceID','eventID','eventDate','year','site','cell','prey','individualCount']])
  if n%500000==0: print('read',n,'in period',period,'valid',valid,flush=True)
d=pd.concat(parts,ignore_index=True);del parts
dup=int(d.occurrenceID.duplicated().sum());d=d.drop_duplicates('occurrenceID')
# An event must have one consistent date, site, year, and cell.
a=d.groupby('eventID')[['eventDate','year','site','cell']].nunique();bad=a.index[(a>1).any(axis=1)];d=d[~d.eventID.isin(bad)].copy()
events=d.groupby('eventID').agg(year=('year','first'),site=('site','first'),cell=('cell','first'),total=('individualCount','sum'),rows=('individualCount','size')).reset_index()
events['site_year']=events.site+'|'+events.year.astype(int).astype(str)
events['positive_event']=events.total.gt(0)
events['year']=events.year.astype(int)
cand=pd.read_csv(P/'full_candidates.csv.gz').query("order=='Lepidoptera'")
g=d.merge(cand[['prey','taxonID']],on='prey',how='inner',validate='many_to_one')
g=g[g.individualCount.gt(0)]
e=events.groupby('cell').agg(events=('eventID','size'),sites=('site','nunique'),years=('year','nunique'),site_years=('site_year','nunique'),all_counts=('total','sum'),all_rows=('rows','sum'),positive_events=('positive_event','sum')).reset_index()
e['eligible']=e.events.ge(20)&e.years.ge(3)
counts=g.groupby('cell').individualCount.sum().rename('matched_counts');e=e.merge(counts,on='cell',how='left').fillna({'matched_counts':0})
e['matched_count_fraction']=e.matched_counts/e.all_counts.clip(lower=1)
e.to_csv(P/'catch_cells.csv',index=False)
# Equal site-year weight: a site's annual mean counts per recorded visit; zeros implicit when a taxon is not recorded.
sy=events.groupby(['cell','site_year']).size().rename('events').reset_index()
g=g.merge(events[['eventID','site_year']],on='eventID',validate='many_to_one')
s=g.groupby(['cell','site_year','taxonID']).individualCount.sum().rename('count').reset_index().merge(sy,on=['cell','site_year'],validate='many_to_one')
s['rate']=s['count']/s.events
out=s.groupby(['cell','taxonID']).agg(rate_sum=('rate','sum'),count=('count','sum'),detected_site_years=('site_year','nunique')).reset_index().merge(e[['cell','site_years','events','eligible']],on='cell',validate='many_to_one')
out['catch_per_event_equal_site_year']=out.rate_sum/out.site_years
out[['cell','taxonID','count','detected_site_years','catch_per_event_equal_site_year']].to_csv(P/'catch_cell_taxon.csv.gz',index=False,compression={'method':'gzip','mtime':0})
# Keep effort aggregates without exact site coordinates or individual observer metadata.
sy.groupby('cell').events.agg(['size','sum','min','max','median']).reset_index().to_csv(P/'catch_effort_audit.csv',index=False)
s={'source_url':url,'doi':'10.15468/j82xqf','license':'CC BY 4.0','sha256':sha,'bytes':f.stat().st_size,'archive_rows':n,'period_rows_2010_2019_FI':period,'valid_initial_rows':valid,'duplicate_occurrence_ids':dup,'inconsistent_event_ids_removed':len(bad),'valid_final_rows':len(d),'distinct_events':len(events),'positive_events':int(events.positive_event.sum()),'sites':events.site.nunique(),'site_years':events.site_year.nunique(),'cells':len(e),'eligible_cells':int(e.eligible.sum()),'eligible_events':int(e.loc[e.eligible,'events'].sum()),'all_count_sum':int(events.total.sum()),'matched_taxa':int(g.taxonID.nunique()),'matched_counts':int(g.individualCount.sum()),'status_counts':statuses,'individual_vs_organism_quantity_disagrees':qty_disagreement}
(P/'catch_receipt.json').write_text(json.dumps(s,indent=2));print(json.dumps(s,indent=2))

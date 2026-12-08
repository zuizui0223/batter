"""PCC11D exact raw-to-clean reconciliation; no inferred absence or effort."""
from pathlib import Path
import hashlib,json
import pandas as pd
HERE=Path(__file__).resolve().parent
raw=HERE/'raw_artifact/original_source.csv';clean=HERE/'intake/yoh_Auto_UC_species_clean.csv'
assert hashlib.sha256(raw.read_bytes()).hexdigest()=='ee4e5f78392e936ae1120832dd45040a60c7cec031e39db0d623e8dcff3dbe1e'
assert hashlib.sha256(clean.read_bytes()).hexdigest()=='cd4dd59e8e6ad93ed60bcd2c568f997cd97b7872846f1377bdd47f84749900c7'
a=pd.read_csv(raw,low_memory=False);b=pd.read_csv(clean)
key=['Season','Location','Transect','Distance','Habitat','Species'];station=key[:-1];assert not b.duplicated(key).any()
z=a.groupby(key,dropna=False).size().rename('raw_count').reset_index().merge(b[key+['No.']],on=key,how='outer',indicator=True,validate='one_to_one')
r={'raw_rows':len(a),'clean_rows':len(b),'raw_grouped_rows':int(a.groupby(key).ngroups),'raw_total':int(z.raw_count.sum()),'clean_total':int(z['No.'].sum()),'match_states':{str(k):int(v) for k,v in z._merge.value_counts().items()},'mismatched_counts':int(z[z._merge.eq('both')].raw_count.ne(z[z._merge.eq('both')]['No.']).sum()),'max_count_difference':float((z.raw_count-z['No.']).abs().max()),'unique_filename_strings':int(a.Filename.nunique()),'unique_codes':int(a.Code.nunique()),'filename_keys':int(a[['Filename']+station].drop_duplicates().shape[0]),'duplicate_filename_within_station_species_rows':int(a.duplicated(['Filename']+key).sum()),'codes_per_station_layer_max':int(a.groupby(station).Code.nunique().max()),'station_layers_per_code_max':int(a[['Code']+station].drop_duplicates().groupby('Code').size().max()),'station_layer_keys':int(a.groupby(station).ngroups),'nominal_station_layer_season_slots':656,'caveat':'Filename and Code are not documented effort identifiers. Only positive classified passes. Do not deduplicate or infer non-detection, independent individuals, uptime or full survey roster from these keys.'}
assert len(z)==len(b) and z._merge.eq('both').all() and r['mismatched_counts']==0
(HERE/'RAW_RECONCILIATION.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
print('RECONCILIATION',json.dumps(r,allow_nan=False),flush=True)

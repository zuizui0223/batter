"""Diagnose sample-day pairing only; no biological scores or date repair."""
from pathlib import Path
import json,hashlib,io
import pandas as pd
HERE=Path(__file__).resolve().parent
p=HERE/'intake_artifact/source_files/boettger/Moth_comm_more_diverse_in_understory_than_canopy_tropical_lowland_rainforest_nw_Ecuador__Individuals.csv'
b=p.read_bytes();assert hashlib.sha256(b).hexdigest()=='6c46ed0ce49459fc7160aefcee3af8238aef054ccc6b0eb253ceed3260e34b54'
d=pd.read_csv(io.BytesIO(b),encoding='cp1252',sep=';')
a=d[['Samplecode','Plot','Date','Stratum']].drop_duplicates().sort_values(['Plot','Date','Stratum'])
x=a.groupby(['Plot','Date']).agg(n=('Samplecode','size'),strata=('Stratum','nunique')).reset_index()
r={'samples':len(a),'samplecodes':int(a.Samplecode.nunique()),'plot_dates':len(x),'paired_plot_dates':int(((x.n==2)&(x.strata==2)).sum()),'unpaired':x[~((x.n==2)&(x.strata==2))].to_dict('records'),'source_sample_ledger':a.to_dict('records'),'decision':'No date repair or cross-campaign scoring; require authoritative pairing key'}
(HERE/'PAIRING_DIAGNOSIS.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
print('PAIRING',json.dumps(r,allow_nan=False),flush=True)

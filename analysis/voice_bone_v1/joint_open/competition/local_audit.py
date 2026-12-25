"""Availability audit only: nearby food records are not contemporaneous resource measures."""
from pathlib import Path
import pandas as pd,numpy as np
O=Path(__file__).resolve().parent;DB=O.parents[3]/'database/tables'
s=pd.read_csv(DB/'sites.csv.gz').query("level=='landscape' and in_synthesis==1").dropna(subset=['lat','lon'])
f=pd.read_csv(DB/'food_links.csv.gz').query("food_kind=='plant'").dropna(subset=['lat','lon','accepted_key'])
a=pd.read_csv(DB/'forest_species.csv.gz').query("method=='capture'")
rows=[]
for _,r in s.iterrows():
 lat=np.radians(f.lat-r.lat);lon=np.radians(f.lon-r.lon)
 km=6371*2*np.arcsin(np.sqrt(np.clip(np.sin(lat/2)**2+np.cos(np.radians(r.lat))*np.cos(np.radians(f.lat))*np.sin(lon/2)**2,0,1)))
 for radius in [10,30,50]:
  h=f[(km<=radius)&f.accepted_key.isin(a[a.landscape_id==r.site_id].accepted_key)]
  rows.append([r.site_id,radius,len(h),h.accepted_key.nunique(),h.study.nunique(),'|'.join(sorted(h.locality.dropna().unique()))])
pd.DataFrame(rows,columns=['forest','radius_km','food_rows','bat_species','studies','locality_labels']).to_csv(O/'local_coverage.csv',index=False)

from pathlib import Path
import pandas as pd, numpy as np, re,hashlib
A=Path('../../../artifacts/v7')
w=[]
for line in ((A/'results').read_text()+(A/'resultB').read_text()).splitlines():
 s=line.split()[0]
 if s.startswith('scoparia'):continue
 l,h=map(float,re.search(r'Wingspan (?:c. )?(\d+)(?:-(\d+))?',line).groups(default='0'))
 w.append([s.replace('-',' ',1),l,h or l,'https://www.ukmoths.org.uk/species/'+s+'/',hashlib.sha256((A/s).read_bytes()).hexdigest()])
pd.DataFrame(sorted(w),columns=['prey','low','high','url','sha256']).to_csv('span.csv',index=False)
import zipfile
z=zipfile.ZipFile(A.parent/'interaction_v1/logghe_dwca.zip')
t,m=[pd.read_csv(z.open(k+'.txt'),sep='\t') for k in ['taxon','measurementorfacts']]
t=t.merge(m.query("measurementType=='Body_size'"));t['prey']=t.scientificName.str.extract(r'^([A-Z][a-z]+ [a-z]+(?:-[a-z]+)?)')[0].str.lower()
t=t[t['class']=='Insecta'];t['rank_size']=t.groupby('order').measurementValue.rank(pct=True)
a=pd.read_csv('../../database/tables/resources.csv.gz').query("site=='Apennines' and kind=='insects in traps'")
k=set(a.taxon.str.lower())|set(pd.read_csv('../forest31_stage_v6/height.csv.gz').prey)
t[t.prey.isin(k)][['order','prey','family','measurementValue','rank_size']].to_csv('extra.csv',index=False)
f=t.assign(large=t.rank_size>=.5).groupby(['order','family']).agg(taxa=('prey','size'),fraction=('large','mean')).reset_index()
f.to_csv('family.csv',index=False)

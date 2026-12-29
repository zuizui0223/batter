import pandas as pd,xml.etree.ElementTree as E,hashlib
from pathlib import Path
src=Path('../../../artifacts/v7/fullTextXML')
assert hashlib.sha256(src.read_bytes()).hexdigest()=='7324c7289fa8632f0ab6e4ef554952db3ddf5e676d93dfa93182917be1968baf'
tables=E.parse(src).findall('.//table-wrap')
def table(i):return [[' '.join(''.join(c.itertext()).split()) for c in r] for r in tables[i-1].findall('.//tr')]
bats='myotis_daubentonii cnephaeus_nilssonii myotis_brandtii myotis_mystacinus plecotus_auritus'.split()
assert table(2)[0][2:]==['Md','En','Mb','Mm','Pa']
data=[]
for no,t,*val in table(2)[1:]:
 if not no:
  if t.endswith('idae'):family=t
  else:order=t
 else:
  for b,x in zip(bats,val,strict=True):
   if int(x):data.append([int(no),b,order,family,t.lower()])
q=pd.DataFrame(data,columns=['id','bat','order','family','prey'])
assert q.id.nunique()==547
q.to_csv('finland_links.csv',index=False)
pd.DataFrame([[b,*[float(x.split()[0]) for x in row[1:]]] for b,row in zip(bats,table(6)[1:],strict=True)],columns=['bat','forearm','lep_span','other_length']).to_csv('finland_sizes.csv',index=False)
import zipfile
z=zipfile.ZipFile(src.parent.parent/'interaction_v1/logghe_dwca.zip')
t,m=[pd.read_csv(z.open(k+'.txt'),sep='\t') for k in ['taxon','measurementorfacts']]
t=t.merge(m.query("measurementType=='Body_size'"));t['prey']=t.scientificName.str.extract(r'^([A-Z][a-z]+ [a-z]+(?:-[a-z]+)?)')[0].str.lower()
t=t[t['class']=='Insecta'];t['size_rank']=t.groupby('order').measurementValue.rank(pct=True)
t[t.prey.isin(q.prey)][['order','prey','size_rank']].to_csv('finland_traits.csv',index=False)
print(len(q),q.merge(t,on=['order','prey']).groupby('bat').size())

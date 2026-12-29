from pathlib import Path
import pandas as pd,numpy as np,zipfile,re,json,hashlib,subprocess
A=Path('../../../artifacts');G=A/'vertical_resources_v1'
pdf=A/'v6/belgium.pdf'
assert hashlib.sha256(pdf.read_bytes()).hexdigest()=='bba915d368416d795aff949800c0c85c0d3a8cb6991039c2a64c915676b4f015'
txt=subprocess.check_output(['pdftotext','-layout',str(pdf),'-']).decode().split('Tabel 6: Top tien')[-1]
names='conistra vaccinii,noctua pronuba,eupsilia transversa,orthosia cerasi,epirrita dilutata,xestia c-nigrum,agrochola circellaris,ochropleura plecta,anorthoa munda,mamestra brassicae'.split(',')
rows=[]
for i,line in enumerate([s for s in txt.splitlines() if re.match(r'^\s*\d+\. ',s)][:10]):
 n=list(map(int,line.split()[-7:]));assert sum(n[:6])==n[6]
 for h,k in zip(range(0,36,7),n): rows.append(['Belgium','Gontrode','tower','Lepidoptera',names[i],h,'upper' if h>=21 else 'lower',k])
assert len(rows)==60
src=[]
for name in ['azores.zip','thai_mothspecies.zip']:
 info=next(k for k in json.load(open('../vertical_resource_transfer_v1/source_manifest.json')) if k['file']==name);src.append(info)
 assert hashlib.sha256((G/name).read_bytes()).hexdigest()==info['sha256']
 z=zipfile.ZipFile(G/name);e,o=[pd.read_csv(z.open(k+'.txt'),sep='\t') for k in ['event','occurrence']]
 if name.startswith('az'):
  e=e[e.samplingProtocol.eq('Sea, Land Air Malaise Trap')&e.locationRemarks.isin(['canopy','understory'])]
  e=e.groupby('locationID').filter(lambda g:len(g)==2 and g.locationRemarks.nunique()==2 and g.eventDate.nunique()==1 and g.sampleSizeValue.nunique()==1)
  assert len(e)==26
 for r in e.itertuples():
  u=o[o.eventID.eq(r.eventID)&o['class'].eq('Insecta')&o.taxonRank.eq('species')]
  for x in u.itertuples():
   if name.startswith('az'):
    n=re.search(r'(\d+) adults?',str(x.lifeStage));n=int(n[1]) if n else 0
    site=['Azores',r.habitat,r.locationID];h=None;up=r.locationRemarks=='canopy'
   else:
    n=x.individualCount;site=['Thailand',r.parentEventID,r.eventID.replace('-C-','-X-').replace('-U-','-X-')];h=float(r.dynamicProperties.split(':')[-1]);up='canopy' in r.samplingProtocol
   if n>0:rows.append(site+[getattr(x,'order'), ' '.join(x.scientificName.lower().split()[:2]),h,'upper' if up else 'lower',n])
d=pd.DataFrame(rows,columns=['project','forest','unit','order','prey','height_m','layer','n'])
d.to_csv('height.csv.gz',index=False,compression={'method':'gzip','mtime':0})
json.dump(src,open('sources.json','w'),indent=2)
z=zipfile.ZipFile(A/'interaction_v1/logghe_dwca.zip')
t,m=[pd.read_csv(z.open(k+'.txt'),sep='\t') for k in ['taxon','measurementorfacts']]
t=t.set_index('id').join(m.pivot(index='id',columns='measurementType',values='measurementValue'));t['prey']=t.scientificName.str.extract(r'^([A-Z][a-z]+ [a-z]+(?:-[a-z]+)?)')[0].str.lower()
t['size_rank']=t.groupby('order').Body_size.rank(pct=True)
L=pd.read_csv('../forest31_stage_v5/inputs/named_diet_links.csv.gz')
t=t[t.prey.isin(set(L.prey)|set(d.prey))][['order','family','prey','Body_size','size_rank','Dispersal_ability']];t.to_csv('traits.csv',index=False)
print(d.groupby('project').n.sum());print(d.merge(L,on=['prey','order']).groupby('project').agg(prey=('prey','nunique'),bat=('bat','nunique')))
print(d.merge(t).groupby('project').prey.nunique())

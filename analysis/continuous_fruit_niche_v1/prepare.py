from pathlib import Path
import pandas as pd,numpy as np,json,re,hashlib
P=Path(__file__).resolve().parent;R=P.parents[1]; A=R.parent/'artifacts/fruit_niche_v1'
GEN=set('artibeus dermanura koopmania enchisthenes uroderma platyrrhinus vampyressa vampyriscus vampyrodes chiroderma mesophylla ectophylla sturnira carollia rhinophylla ametrida sphaeronycteris centurio pygoderma phyllops ardops ariteus stenoderma'.split())
def key(x):
 if pd.isna(x):return None
 x=str(x).strip().replace('_',' ').lower()
 m=re.fullmatch(r'([a-z]+) ([a-z]+(?:-[a-z]+)?)',x)
 return x if m and m[2] not in ('sp','spp','cf','aff','indet','unknown','morphospecies','nov','spec') else None
def save(d,n):d.to_csv(P/n,index=False,compression={'method':'gzip','mtime':0} if n.endswith('.gz') else None)
# Full original receipts, not republishing raw source.
files=[A/'fruit.xlsx',A/'manu.rda',A/'gift_meta.json']+[A/f'gift_species_{i}.json' for i in range(0,600000,100000)]+[A/f'gift_height_{i}.json' for i in range(0,70231,10000)]
assert len(files)==17
receipt=[{'file':f.name,'bytes':f.stat().st_size,'sha256':hashlib.sha256(f.read_bytes()).hexdigest()} for f in files]
save(pd.DataFrame(receipt),'source_receipts.csv')
s=pd.concat([pd.DataFrame(json.loads(f.read_text())) for f in files if 'gift_species_' in f.name],ignore_index=True)
h=pd.concat([pd.DataFrame(json.loads(f.read_text())) for f in files if 'gift_height_' in f.name],ignore_index=True)
assert len(s)==371239 and s.work_ID.is_unique and len(h)==70231 and h.work_ID.is_unique
h=h.merge(s[['work_ID','work_species']],on='work_ID',how='left',validate='one_to_one');h['plant']=h.work_species.map(key)
h['plant_height_m']=pd.to_numeric(h.trait_value,errors='coerce')
h=h[h.plant.notna()&h.plant_height_m.gt(0)&~h.plant.duplicated(keep=False)].copy()
h=h.set_index('plant')
p=pd.read_excel(A/'fruit.xlsx',sheet_name='dataset');p['plant']=p['GEN_ sp.'].map(key)
p=p[p.plant.notna()&p.SOURCE.notna()].copy()
for col in ['FRDIAM','SDIAM','FRLENG']:
 p[col]=pd.to_numeric(p[col],errors='coerce');p.loc[p[col]<=0,col]=np.nan
pr=p.groupby(['plant','SOURCE'])[['FRDIAM','SDIAM','FRLENG']].median().groupby('plant').median().rename(columns={'FRDIAM':'fruit_width_mm','SDIAM':'seed_width_mm','FRLENG':'fruit_length_mm'})
# Source includes genus means without flags in R package; sensitivity only.
import rdata
x=rdata.read_rda(A/'manu.rda')['traits_plants'].to_pandas()
x.index=x.index.map(key);x=x[x.index.notna()];x=x[~x.index.duplicated(keep=False)]
x=x[['Plant.height..m.','Fruit.width..mm.']].rename(columns={'Plant.height..m.':'manu_height_m','Fruit.width..mm.':'manu_width_mm'})
f=pd.read_csv(R/'database/tables/food_links.csv.gz',low_memory=False)
f['plant']=f.food.map(key);f['bat']=f.accepted_key
new=f[f.source.str.startswith('seed-dispersal networks',na=False)&f.plant.notna()&f.lat.notna()&f.lon.notna()&f.study.notna()&f.bat.notna()].copy()
new=new[new.bat.str.split('_').str[0].isin(GEN)]
new['region']='New';new['unit']=new.study+'|'+new.lat.astype(str)+'|'+new.lon.astype(str)
old=f[f.food_kind.eq('plant, fruit')&f.plant.notna()&f.study.notna()&f.locality.notna()&f.bat.notna()].copy()
old['region']='Old';old['unit']=old.study+'|'+old.locality
L=pd.concat([new,old],ignore_index=True)[['region','unit','study','locality','lat','lon','bat','plant','source']].drop_duplicates(['region','unit','bat','plant'])
L=L.join(h[['plant_height_m','work_ID','n','references']],on='plant').join(pr,on='plant').join(x,on='plant')
save(L,'diet_links.csv.gz')
print('base links',len(L),'plants',L.plant.nunique(),'bats',L.bat.nunique(),'units',L.unit.nunique())
print('GIFT exact positive plants',len(h),'Pizo exact plants',len(pr),'fruitwidth',pr.fruit_width_mm.count(),'seedwidth',pr.seed_width_mm.count())
C=[]
for region,d in L.groupby('region'):
 for c in ['plant_height_m','fruit_width_mm','seed_width_mm','manu_height_m','manu_width_mm']:
  m=d[d[c].gt(0)]
  C.append([region,c,len(d),d.plant.nunique(),d.bat.nunique(),d.unit.nunique(),len(m),m.plant.nunique(),m.bat.nunique(),m.unit.nunique()])
save(pd.DataFrame(C,columns=['region','endpoint','links','plants','bats','units','match_links','match_plants','match_bats','match_units']),'coverage.csv')
print(pd.read_csv(P/'coverage.csv').to_string(index=False))

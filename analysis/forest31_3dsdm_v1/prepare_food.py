"""Exact plant trait joins from independent sources; strip local diet observations."""
from pathlib import Path
import re,unicodedata,sys,hashlib
import numpy as np,pandas as pd
P=Path(__file__).parent;I=P/'inputs';F=Path(sys.argv[1]);fruit=Path(sys.argv[2]);atl=Path(sys.argv[3])
def name(x):
 s=' '.join(unicodedata.normalize('NFKD',str(x)).encode('ascii','ignore').decode().lower().replace('_',' ').split())
 return s if re.fullmatch('[a-z-]+ [a-z-]+',s) and s.split()[1] not in ['sp','spp','cf','aff'] else None
def save(d,n):d.to_csv(I/n,index=False,compression={'method':'gzip','mtime':0} if n.endswith('.gz') else None)
g=pd.read_csv(F/'gift_plant_traits.csv.gz',low_memory=False);g=g[g.trait.eq('maxheight')].copy();g['max_stature']=pd.to_numeric(g.trait_value,errors='coerce');g=g[g.max_stature.between(.05,120)]
h=g.groupby('plant').max_stature.median()
p=pd.read_excel(fruit,sheet_name='dataset');p['plant']=p['GEN_ sp.'].map(name);p['width']=pd.to_numeric(p.FRDIAM,errors='coerce');p=p[p.width.gt(0)&p.plant.notna()]
# Equal source medians, then species median, consistent with PR178.
w=p.groupby(['plant','SOURCE'],dropna=False).width.median().groupby('plant').median()
m=pd.read_csv(F/'manu_crop_traits.csv');m=m[m.fruit_width_mm.gt(0)].groupby('plant').fruit_width_mm.median()
width=w.combine_first(m)
c=pd.DataFrame({'plant':sorted(set(h.index)|set(width.index))});c['max_stature']=c.plant.map(h);c['fruit_width_mm']=c.plant.map(width);c['width_source']=np.where(c.plant.isin(w.index),'Pizo measured fruit','Manu fruit fallback');c.loc[c.fruit_width_mm.isna(),'width_source']='missing'
B=pd.read_csv(P.parent/'continuous_fruit_niche_v1/diet_links.csv.gz')
B=B[B.region.eq('New')].copy();B['source_group']='B64C';B['bat_key']=B.bat;B['plant']=B.plant.map(name);B=B[['source_group','study','unit','lat','lon','bat_key','plant','locality']]
A=pd.read_csv(atl,encoding='latin1',low_memory=False)
A=A[A.Frug_Order.eq('Chiroptera')&A['Type of Interaction'].eq('Mutualistic')&A.Precision.eq('preciso')].copy()
A['bat_key']=A.Frugivore_Species.map(name).str.replace(' ','_');A['plant']=A.Plant_Species.map(name)
A=A.rename(columns={'Latitude':'lat','Longitude':'lon','Study reference':'study','Study_Location':'locality'});A['source_group']='ATLANTIC';A['unit']=A.study+'|'+A.lat.astype(str)+'|'+A.lon.astype(str);A=A[B.columns]
D=pd.concat([B,A],ignore_index=True);D=D.dropna(subset=['bat_key','plant','lat','lon','study','unit'])
D=D.drop_duplicates(['source_group','unit','bat_key','plant'])
f=pd.read_csv(P.parent/'forest31_macro_bridge_v1/outputs/forest31_coverage.csv').dropna(subset=['lat','lon'])
coords=np.radians(f[['lat','lon']].to_numpy(float));ll=np.radians(D[['lat','lon']].to_numpy(float))
da=(ll[:,None,0]-coords[None,:,0]);do=(ll[:,None,1]-coords[None,:,1]);dist=6371*2*np.arcsin(np.sqrt(np.clip(np.sin(da/2)**2+np.cos(ll[:,None,0])*np.cos(coords[None,:,0])*np.sin(do/2)**2,0,1)))
D['nearest_forest_km']=dist.min(axis=1);D['nearest_forest']=f.forest.to_numpy()[dist.argmin(axis=1)]
D['eligible_location']=D.nearest_forest_km.gt(25)
# Avoid putting named focal studies with near-but-coarse coordinates in training. Normalize common named reserve tokens.
tokens=['paracou','nouragues','madreselva','riodoce','salto morato','saltomorato','morro do elefante','carlos botelho','carlosbotelho','paranapiacaba','catuaba','caparu','guaribas','rio itaya','rioitaya','guanacharacal','guacharacal','pinkaiti','morro sao pedro','dzibilchaltun','pedras grandes','pedrasgrandes','bdffp','amana']
def normalized(s):return re.sub('[^a-z0-9]','',unicodedata.normalize('NFKD',str(s)).lower())
D['named_focal']=D.locality.map(normalized).map(lambda s:any(normalized(t) in s for t in tokens))
D['eligible_location']&=~D.named_focal
# Retain no precise external site coordinates in exported training aggregate; source diet rows already recorded in parent.
D=D.merge(c,on='plant',how='left',validate='many_to_one');D['log_stature']=np.log(D.max_stature);D['log_width']=np.log(D.fruit_width_mm)
E=D[D.eligible_location].copy();E['study_group']=E.study.map(normalized)
# Study-source overlap: record source memberships, equal species after equal study/unit means; not independent replications.
# Per study/location/diet taxon, dedupe exact same plant across sources where same normalized study and location round.
E['unit_key']=E.study_group+'|'+E.lat.round(2).astype(str)+'|'+E.lon.round(2).astype(str)
E=E.drop_duplicates(['unit_key','bat_key','plant'])
s=[]
for mode,cols in [('stature',['log_stature']),('dual',['log_stature','log_width'])]:
 for (bat,unit),q in E.groupby(['bat_key','unit_key']):
  k=q.dropna(subset=cols)
  if len(k)<2 or len(k)/len(q)<.25:continue
  r=dict(mode=mode,bat_key=bat,unit=unit,study=q.study.iloc[0],n_plants=len(q),n_matched=len(k),min_distance_km=q.nearest_forest_km.min(),sources=';'.join(sorted(q.source_group.unique())))
  # Retain within-portfolio spread; dispersion from actual documented used taxa, not preference width.
  for col in cols:r[col]=k[col].mean();r[col+'_var']=k[col].var(ddof=0)
  s.append(r)
U=pd.DataFrame(s);save(U,'diet_training_units.csv');save(D.groupby(['source_group','eligible_location','named_focal']).agg(rows=('plant','size'),species=('bat_key','nunique')).reset_index(),'diet_location_audit.csv')
# Compact resource trait table: full independent candidate pool retained with height and actual within-source abundance/presence weights.
R=pd.read_csv(P.parent/'forest31_plant_potential_v1/outputs/local_plant_resource_membership.csv.gz')
R=R[R.panel.eq('presence_union_15km')|R.panel.eq('presence_union_5km')].copy();R['resource_panel']=R.panel
R=R[['forest','plant','resource_panel','weight','fleshy_confirmed','h','sigma','height_source']]
L=pd.read_csv(P.parent/'forest31_inventory_v2/outputs/local_taxon_composition.csv.gz')
L=L[L.scope.eq('named_forest_historical')].copy();L['resource_panel']='named_counts';L=L[R.columns]
R=pd.concat([R,L],ignore_index=True);R=R[R.fleshy_confirmed.eq(True)&R.h.gt(0)&R.sigma.gt(0)&R.plant.notna()].merge(c,on='plant',how='left',validate='many_to_one')
R['log_stature']=np.log(R.max_stature);R['log_width']=np.log(R.fruit_width_mm)
assert not R.duplicated(['forest','plant','resource_panel']).any()
save(R,'fruit_resource_candidates.csv.gz')
# retain source refs and source hashes; source reuse includes overlap with prior PRs.
receipts=[]
for path,src,url in [(F/'gift_plant_traits.csv.gz','PR189 GIFT maxheight','parent PR189 plant trait snapshot'),(F/'manu_crop_traits.csv','PR189 Manu','parent PR189 Manu crop trait source'),(fruit,'Pizo Neotropical fruit morphology','parent PR178 original fruit.xlsx'),(atl,'ATLANTIC Frugivory','https://doi.org/10.1002/ecy.1818'),(P.parent/'continuous_fruit_niche_v1/diet_links.csv.gz','B64C positive diet subset','parent PR178 original positive diet records')]:
 receipts.append(dict(source=src,source_locator=url,bytes=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
save(pd.DataFrame(receipts),'food_source_receipts.csv')
T=pd.read_csv(P.parent/'forest31_macro_bridge_v1/outputs/global_functional_species.csv.gz')
q=U.merge(T,on='bat_key');print('Diet training by mode after focal exclusion');print(q.groupby('mode').agg(units=('unit','size'),bats=('bat_key','nunique'),genera=('genus','nunique')).to_string());print('Complete traits');print(q.dropna(subset=['ln_mass','ln_d3','ln_d5','ln_peak']).groupby('mode').agg(units=('unit','size'),bats=('bat_key','nunique'),genera=('genus','nunique')).to_string())
print('Eligible location',D.eligible_location.sum(),len(D));print('Independent resource candidates',len(R),R.plant.nunique())

"""Recover a source-keyed plant-only flora/traits/phenology snapshot. No bat diet tables read."""
import argparse,hashlib,json,re,zipfile
from pathlib import Path
import numpy as np,pandas as pd
import pyreadr
P=Path(__file__).parent
ap=argparse.ArgumentParser();ap.add_argument('--raw',type=Path,required=True);ap.add_argument('--parent-raw',type=Path,required=True);ap.add_argument('--out',type=Path,default=P/'inputs');a=ap.parse_args();R=a.raw;O=a.out;O.mkdir(exist_ok=True,parents=True)
def save(df,name):
 df.to_csv(O/name,index=False,compression={'method':'gzip','mtime':0} if name.endswith('.gz') else None)
def binom(x):
 s=str(x).strip().lower().replace('_',' ')
 m=re.match(r'^([a-z][a-z-]*)\s+([a-z][a-z-]*)(?:\s|$|\()',s)
 if not m:return None
 g,sp=m.groups()
 if sp in ['sp','spp','cf','aff','indet','unknown','species','hybrid','s','var','subsp','unidentified'] or g in ['indet','unknown','unidentified','nan','none']:return None
 return g+' '+sp
def jsondf(n):return pd.DataFrame(json.loads(n.read_text()))
# GIFT: keep source reference IDs, agreement, global (not site-specific) species heights, fruit type and timing.
tax=pd.concat([jsondf(x) for x in sorted(R.glob('gift_species*.json')) if x.stat().st_size>2],ignore_index=True)
assert tax.work_ID.is_unique;tax['plant']=tax.work_species.map(binom)
gift_specs={'fleshy':['gift_fleshy.json'],'type':['gift_type.json'],'dispersal':['gift_disp.json'],'meanheight':['gift_meanheight0.json','gift_meanheight10000.json'],'maxheight':[x.name for x in sorted(R.glob('gift_maxheight*.json'))],'fruitstart':['gift_fruitstart.json'],'fruitend':['gift_fruitend.json']}
gs=[]
for trait,fn in gift_specs.items():
 d=pd.concat([jsondf(R/x) for x in fn],ignore_index=True).merge(tax[['work_ID','plant','work_species']],on='work_ID',validate='many_to_one')
 d=d[d.plant.notna()&(d.agreement.isna()|d.agreement.ge(.66))].copy();d['trait']=trait;gs.append(d[['plant','work_ID','work_species','trait','trait_value','agreement','references']])
g=pd.concat(gs,ignore_index=True);save(g,'gift_plant_traits.csv.gz')
# Pizo and FRUBASE explicitly fleshy fruit sources; use morphology only, no animal diets.
pz=pd.read_excel(R/'pizo.xlsx',sheet_name='dataset');pz['plant']=pz['GEN_ sp.'].map(binom);pz=pz[pz.plant.notna()&pz.FAM.notna()&pz.GEN.notna()];pz['source']='Pizo 2025'
with zipfile.ZipFile(R/'frubase.zip') as z:
 n=next(n for n in z.namelist() if n.endswith('/inst/analyses/frubase.tsv'));fr=pd.read_csv(z.open(n),sep='\t',comment='#',encoding='latin1',on_bad_lines='skip')
fr['plant']=(fr.gen.astype(str)+' '+fr.sp.astype(str)).map(binom);fr=fr[fr.plant.notna()&fr.fruit.notna()];fr['source']='FRUBASE'
crop=next(iter(pyreadr.read_r(str(R/'fundiv.rda')).values())).reset_index();crop.columns=['plant_raw','fruit_length_mm','fruit_width_mm','plant_height_m','crop_mass_g'];crop['plant']=crop.plant_raw.map(binom);crop=crop[crop.plant.notna()]
save(crop,'manu_crop_traits.csv')
morph=pd.concat([pz[['plant','source']],fr[['plant','source']],crop[['plant']].assign(source='Nowak et al. Manu crop')]).drop_duplicates()
save(morph,'fleshy_species_evidence.csv')
# Tallo direct tree height measurements, independent of focal bats; distributions are sampled allometry, not local census density.
with zipfile.ZipFile(R/'tallo.zip') as z:t=pd.read_csv(z.open('Tallo.csv'),low_memory=False)
t['plant']=t.species.map(binom);t['genus']=t.genus.str.lower()
h=t[t.height_outlier.eq('N')&t.height_m.gt(0)&t.plant.notna()].copy()
ht=h.groupby('plant').height_m.agg(n='size',height_m='median',q10=lambda x:x.quantile(.1),q90=lambda x:x.quantile(.9)).reset_index()
save(ht,'tallo_species_height.csv')
# Fit local Nouragues height vs DBH allometries, and Tallo species >=10 observations to transfer only if taxon observed.
hd=next(iter(pyreadr.read_r(str(a.parent_raw/'nouragues_hd.rda')).values()));hd['plant']=(hd.genus.astype(str)+' '+hd.species.astype(str)).map(binom)
hd=hd[hd.D.gt(0)&hd.H.gt(0)].copy();save(hd,'nouragues_height_samples.csv')
def fit_fit(df,h,d,keys):
 out=[]
 for k,z in df.dropna(subset=keys+[h,d]).groupby(keys):
  if len(z)<10 or z[d].nunique()<4:continue
  xx=np.log(z[d].to_numpy());yy=np.log(z[h].to_numpy());slope,intercept=np.polyfit(xx,yy,1)
  if not .05<=slope<=1.2:continue
  out.append(dict(plant=k[0] if isinstance(k,tuple) else k,n=len(z),intercept=intercept,slope=slope,sd=np.std(yy-intercept-slope*xx),dmin=z[d].min(),dmax=z[d].max()))
 return pd.DataFrame(out)
fit=fit_fit(h[h.stem_diameter_cm.gt(0)],'height_m','stem_diameter_cm',['plant']);save(fit,'tallo_allometry.csv')
# Same named forests, actual individuals from independently collected inventories.
nt=next(iter(pyreadr.read_r(str(a.parent_raw/'nouragues_trees.rda')).values()));nt['plant']=(nt.Genus.astype(str)+' '+nt.Species.astype(str)).map(binom);nt['dbh_cm']=nt.D;nt['forest']='Nouragues';nt['year']=2012;nt['plot']=nt.Plot.astype(str);nt['area_ha']=np.nan
pt=next(iter(pyreadr.read_r(str(a.parent_raw/'paracou_trees.rda')).values()));pt=pt[pt.CodeAlive.eq(True)].copy();pt['plant']=(pt.Genus.astype(str)+' '+pt.Species.astype(str)).map(binom);pt['dbh_cm']=pt.CircCorr/np.pi;pt['forest']='Paracou';pt['year']=pt.CensusYear;pt['plot']=pt.Plot.astype(str);pt['area_ha']=pt.PlotArea
trees=pd.concat([nt[['forest','plot','year','area_ha','plant','dbh_cm']],pt[['forest','plot','year','area_ha','plant','dbh_cm']]],ignore_index=True);save(trees,'named_tree_stems.csv.gz')
# Independent specimen-level assessment: each barcode once, >=2 scorers; majority fruit presence with ties missing.
ph=pd.read_csv(R/'harvard_phen.csv',usecols=['barcode','scientific_name','anonymized_username','fruit','state','month','year'],low_memory=False)
ph['plant']=ph.scientific_name.map(binom);ph=ph.dropna(subset=['barcode','plant','fruit','month','year']);ph=ph[ph.month.between(1,12)];ph['positive']=ph.fruit.gt(0)
# prevent repeated worker from weighting a specimen; conflicting duplicate worker entries are averaged.
ph=ph.groupby(['barcode','plant','state','month','year','anonymized_username'],dropna=False).positive.mean().reset_index()
ph=ph.groupby(['barcode','plant','state','month','year'],dropna=False).positive.agg(vote='mean',workers='size').reset_index()
ph=ph[ph.workers.ge(2)&ph.vote.ne(.5)];ph['with_fruit']=ph.vote.gt(.5)
phm=ph.groupby(['plant','month']).with_fruit.agg(specimens='size',fruit_positive='sum').reset_index()
save(phm,'harvard_species_month.csv');save(ph.groupby(['plant','state','month'],dropna=False).with_fruit.agg(specimens='size',fruit_positive='sum').reset_index(),'harvard_species_state_month.csv')
save(pd.DataFrame([dict(raw_scored_rows=len(pd.read_csv(R/'harvard_phen.csv',usecols=['barcode'])),specimens=len(ph),species=ph.plant.nunique(),fruit_positive=int(ph.with_fruit.sum()))]),'phenology_receipt.csv')
# All 31 forests retained. sPlot plots: report proximity and coordinate uncertainty; never exact forest by distance alone.
f=pd.read_csv(P.parent/'forest31_resource_shift_v1'/'outputs/coverage31.csv')
sp=pd.read_csv(R/'splot_header.txt',sep='\t',low_memory=False)
spm=pd.read_csv(R/'splot_metadata.txt',sep='\t',usecols=['PlotObservationID','Project','Remarks','Original_plotID','DB_BIBTEXKEY'])
sp=sp.merge(spm,on='PlotObservationID',validate='one_to_one')
selected=[]
for z in f.dropna(subset=['lat','lon']).itertuples():
 u=np.radians(sp.Latitude-z.lat);v=np.radians(sp.Longitude-z.lon);ds=6371*2*np.arcsin(np.minimum(1,np.sqrt(np.sin(u/2)**2+np.cos(np.radians(z.lat))*np.cos(np.radians(sp.Latitude))*np.sin(v/2)**2)))
 q=sp[(ds<=30)&sp.is_forest.eq(True)].copy();q['distance_km']=ds[q.index];q['forest']=z.forest
 selected.append(q[['forest','PlotObservationID','Dataset','Project','Original_plotID','DB_BIBTEXKEY','Date_of_recording','Latitude','Longitude','Location_uncertainty','Releve_area','Plant_recorded','Height_trees_highest','distance_km']])
spx=pd.concat(selected,ignore_index=True);save(spx,'splot_near_reference_plots.csv')
chunks=[]
for z in pd.read_csv(R/'splot_DT.txt',sep='\t',chunksize=200000,low_memory=False,encoding_errors='replace'):
 q=z[z.PlotObservationID.isin(spx.PlotObservationID)].copy()
 if len(q):chunks.append(q)
spdt=pd.concat(chunks).merge(spx[['forest','PlotObservationID','distance_km','Location_uncertainty']],on='PlotObservationID',validate='many_to_many')
spdt['plant']=spdt.Species.map(binom);save(spdt,'splot_near_reference_species.csv.gz')
# iNaturalist & GBIF flora occurrence lists, not local stem count or availability. Count retained only as recording-effort metadata.
occ=[];receipt=[]
for x in sorted((R/'occurrence').glob('*.json')):
 j=json.loads(x.read_text());ff=j['forest'];radius=j['radius_square_km']
 for r in j['inat']:
  if r['rank']=='species':occ.append(dict(forest=ff,radius_km=radius,source='iNaturalist',original_name=r['name'],plant=binom(r['name']),record_count=r['count']))
 receipt.append(dict(forest=ff,radius_km=radius,source='iNaturalist',records_or_total_taxa=j.get('inat_total'),returned_names=len(j['inat']),error=j.get('inat_error','')))
 # GBIF individual occurrence page samples only if no facet source, separate evidence.
 if j['gbif']:
  q=pd.DataFrame(j['gbif']).drop_duplicates('key').groupby('name').size()
  for name,n in q.items():occ.append(dict(forest=ff,radius_km=radius,source='GBIF_page_sample',original_name=name,plant=binom(name),record_count=n))
# Prefer facet results to offset page; two API attempts are identical target queries, not independent.
seen=set()
for folder in ['facets','facets1000']:
 for x in sorted((R/folder).glob('*.json')):
  j=json.loads(x.read_text());ff=j['forest'];radius=j['radius_square_km'];key=(ff,radius)
  if key in seen:continue
  seen.add(key)
  for r in j['facet']:occ.append(dict(forest=ff,radius_km=radius,source='GBIF_scientificName_facet',original_name=r['name'],plant=binom(r['name']),record_count=r['count']))
  receipt.append(dict(forest=ff,radius_km=radius,source='GBIF_scientificName_facet',records_or_total_taxa=j['total_records'],returned_names=len(j['facet']),error='',facet_capped=len(j['facet'])>=1000))
save(pd.DataFrame(occ),'flora_occurrence_names.csv.gz');save(pd.DataFrame(receipt),'flora_source_receipts.csv')
# Source receipts, raw payloads archived locally. Hash only raw data used.
files=[R/'splot_header.txt',R/'splot_DT.txt',R/'splot_metadata.txt',R/'tallo.zip',R/'harvard_phen.csv',R/'pizo.xlsx',R/'frubase.zip',R/'fundiv.rda']+list(R.glob('gift*.json'))+list((R/'occurrence').glob('*.json'))+list((R/'facets').glob('*.json'))+list((R/'facets1000').glob('*.json'))+[a.parent_raw/x for x in ['nouragues_hd.rda','nouragues_trees.rda','paracou_trees.rda']]
save(pd.DataFrame([dict(file=str(x.relative_to(R)) if x.is_relative_to(R) else 'PR187/'+x.name,bytes=x.stat().st_size,sha256=hashlib.sha256(x.read_bytes()).hexdigest()) for x in files]),'raw_receipts.csv')
print('global source: Tallo',len(t),'sPlot',len(sp),'GIFT taxon IDs',len(tax),'GIFT traits',len(g),'Harvard consensus',len(ph),'morphology species',morph.plant.nunique(),'occurrence rows',len(occ),'sPlot selected',len(spx),'plant stems',len(trees))

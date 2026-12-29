"""Prepare new source-specific evidence. Run on raw inputs collected as documented in SOURCES.md."""
import argparse,hashlib,re,json
from pathlib import Path
import numpy as np,pandas as pd
p=argparse.ArgumentParser();p.add_argument('--raw',type=Path,required=True);p.add_argument('--gedi',type=Path,required=True);p.add_argument('--previous-gedi',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
raw=a.raw;out=a.out
def save(d,n):d.to_csv(out/n,index=False,compression={'method':'gzip','mtime':0} if n.endswith('.gz') else None)
# Same six 5-m bins and QA as earlier verified GEDI v1, not remote sensing of prey.
rows=[];receipts=[]
cols=['pavd_z_'+str(i) for i in range(1,7)]
for s in pd.read_csv(a.gedi/'candidates.csv').itertuples():
 f=a.gedi/'raw'/(s.forest+'.csv.gz')
 if not f.exists():continue
 d=pd.read_csv(f,dtype={'shot_number':'uint64'}).drop_duplicates('shot_number')
 receipts.append(dict(forest=s.forest,raw_shots=len(d),sha256=hashlib.sha256(f.read_bytes()).hexdigest(),source='GFZ GEDIDB V003 public S3'))
 v=d[cols];distance=111.2*np.hypot(d.latitude-s.lat,(d.longitude-s.lon)*np.cos(np.deg2rad(s.lat)))
 quality=d.l2b_quality_flag_rel3.eq(1)&d.sensitivity.between(.9,1)&d.pgap_theta.between(0,1)&d.rh_99.between(5,90)&np.isfinite(v).all(axis=1)&v.ge(0).all(axis=1)&v.sum(axis=1).gt(0)
 for sup,mask in [('5km',quality&distance.le(5)),('2km',quality&distance.le(2)),('highQ',quality&distance.le(5)&d.sensitivity.ge(.95))]:
  h=d[mask];v=h[cols]
  r=dict(forest=s.forest,support=sup,shots=len(h),days=h.time.nunique(),eligible=len(h)>=30 and h.time.nunique()>=2,low=v.iloc[:,:2].mean().mean(),high=v.iloc[:,4:6].mean().mean(),middle=v.iloc[:,2:4].mean().mean(),rh99=h.rh_99.mean(),pgap=h.pgap_theta.mean(),mean_canopy_ge20=h.rh_99.mean()>=20,lat=s.lat,lon=s.lon)
  r.update({f'p{i}':v.iloc[:,i].mean() for i in range(6)});rows.append(r)
old=pd.read_csv(a.previous_gedi);old['source']='PR167 previously verified footprint profiles'
new=pd.DataFrame(rows);new['source']='new GFZ GEDIDB V003';g=pd.concat([old,new],ignore_index=True);assert not g.duplicated(['forest','support']).any()
save(g,'gedi_profiles.csv');save(pd.DataFrame(receipts),'gedi_new_receipts.csv')
# Published Table 1: extract HME-specific measured means. Multiple harmonics can be maxima.
# Parsing the fixed-column layout, no allocation of pooled taxa to individual species.
txt=(raw/'whisper_amazon.txt').read_text(); table=txt.split('Table 1 Call parameter values',1)[1].split('The predominant diet',1)[0]
hmes=[];name=None
for line in table.splitlines():
 m=re.search(r'(?<![\d.])([1-5])\s+(\d+(?:\.\d+)?)\s*±',line)
 if not m:continue
 prefix=line[:m.start()].strip(); names=re.findall(r'([A-Z][a-z]+\s+[a-z]+(?:/[a-z]+)?)\s*\(',prefix)
 # Dermanura pooled row has no opening parenthesis on same line. Micronycteris pooled also explicit.
 if names:name=names[-1]
 elif 'Dermanura cinereus/gnomus' in prefix:name='Dermanura cinereus/gnomus'
 if name is None:continue
 # Boundaries after peak frequency: two numeric min/max fields then further table columns
 rest=line[m.start():]; fields=re.split(r'\s{2,}',rest.strip())
 # Usually HME and peak separated by 5+ spaces
 if len(fields)<8:continue
 try:
  hme=int(fields[0]);peak=float(re.match(r'\d+(?:\.\d+)?',fields[1]).group());hi=float(fields[2]);lo=float(fields[3]);duration=float(re.match(r'\d+(?:\.\d+)?',fields[6]).group());n_bats=None if fields[7]=='-' else int(fields[7]);n_pulses=int(fields[8])
 except (ValueError,AttributeError,IndexError):continue
 hmes.append(dict(name=name,hme=hme,peak_khz=peak,maximum_khz=hi,minimum_khz=lo,duration_ms=duration,n_bats=n_bats,n_pulses=n_pulses,line=line.strip()))
h=pd.DataFrame(hmes)
# Pooled original names may not be propagated; explicit grouped labels.
h.loc[h.name.eq('Micronycteris microtis'),'name']='Micronycteris microtis/megalotis'
assert h.name.str.contains('Mesophylla macconnelli').sum()==2
save(h.drop(columns='line'),'amazon_harmonic_table.csv')
# Numeric species-level source summaries, not merged across incompatible recording contexts.
ac=[]
def add(name,source,peak,duration,bw,n,context,flag):
 ac.append(dict(original_name=name,source=source,peak_khz=peak,duration_ms=duration,bandwidth_khz=bw,source_n=n,context=context,qualification=flag))
for name,z in h.groupby('name'):
 if '/' in name:continue
 # Max-energy harmonic with most pulses, ties not resolved by choosing higher frequency; pulse-weighted mean of HME group means.
 add(name,'doi:10.1007/s13364-020-00503-0',np.average(z.peak_khz,weights=z.n_pulses),np.average(z.duration_ms,weights=z.n_pulses),np.nan,z.n_pulses.sum(),'BDFFP 2011–2014, post-hand-release flight calls, stress calls excluded','pulse-weighted HME means; max/min are extrema not mean bandwidth')
# Leiser: explicit raw acquisition, Hz/seconds from the numeric columns and published methodology.
l=pd.read_csv(raw/'leiser_acoustic.csv')
for name,z in l.groupby('Species'):
 add(name,'doi:10.5061/dryad.95x69p8g9',z['peak freq(max)'].median()/1000,z.duration.median()*1000,z['bandw(max)'].median()/1000,len(z),'Costa Rica hand release, 2017','median recorded individual summaries; Hz/s converted')
# Molossus: published cutoffs are kHz (supplement header Hz is inconsistent with numeric values ~30 and article).
m=pd.read_excel(raw/'molossus_s2.xls',engine='xlrd')
m=m.rename(columns=lambda x:str(x).strip())
for name,z in m.groupby('sp'):
 name=str(name).replace('M.','Molossus ',1)
 peak=pd.to_numeric(z['Peak Freq (Hz)'],errors='coerce');lo=pd.to_numeric(z['Low Freq (Hz)'],errors='coerce');hi=pd.to_numeric(z['High Freq (Hz)'],errors='coerce')
 if peak.notna().sum()==0 or not 10<peak.median()<150:continue
 add(name,'doi:10.1371/journal.pone.0238261.s002',peak.median(),np.nan,(hi-lo).median(),peak.notna().sum(),'multiple geographic localities; calls','reported numerical frequencies are kHz as in paper thresholds; supplement header says Hz; duration unit unresolved')
# Published source PPBio (species account, mean FME, no sample n).
s=(raw/'ppbio_alitonus.html').read_text()
assert re.search(r'59\s*kHz',s,re.I)
add('Pteronotus alitonus','https://ppbio.inpa.gov.br/en/Bat_Library/Species/Pteronotus_alitonus',59,np.nan,np.nan,np.nan,'Amazon regional species account, CF-FM','reported mean maximum energy frequency; sample size unspecified')
save(pd.DataFrame(ac),'acoustic_source_profiles.csv')
# Nouragues seed rain actual time series, *ground traps*; not resource height, not edible fruit biomass.
seed=pd.read_csv(raw/'nouragues_seedfall_web.tsv',sep='\t');assert len(seed)==11700 and seed.sp.nunique()==45 and seed.Census.nunique()==260 and not seed.duplicated(['sp','Census']).any()
assert seed.Lacking.eq('yes').eq(seed.quantity.isna()).all()
seed['month']=pd.to_datetime(seed.Date).dt.month
# monthly climatology from censuses with explicit nonmissing observations
seed['observed']=seed.Lacking.eq('no')
sd=seed.groupby(['sp','month']).agg(censuses=('Census','size'),observed=('observed','sum'),quantity_mean=('quantity','mean'),seed_density_mean=('seedens','mean'),quantity_sum=('quantity',lambda x:x.sum(min_count=1))).reset_index()
sd.insert(0,'forest','Nouragues');save(sd,'nouragues_seedfall_monthly.csv')
# Counts of mapped standing woody stems. Sampled tree-height dataset separate from full-diameter censuses.
import pyreadr
for filename,key,forest,year in [('nouragues_trees.rda','NouraguesTrees','Nouragues',2012),('paracou_trees.rda','Paracou6_2016','Paracou',2016)]:
 d=pyreadr.read_r(str(raw/filename))[key]
 if 'CodeAlive' in d:d=d[d.CodeAlive.eq(True)].copy()
 d['plant_genus']=d.Genus.astype('string').str.strip().str.lower();d['plant_species']=d.Species.astype('string').str.strip().str.lower()
 g=d.groupby(['plant_genus','plant_species'],dropna=False).size().rename('standing_stems').reset_index();g.insert(0,'forest',forest);g.insert(1,'year',year)
 save(g,forest.lower()+'_standing_stems.csv')
d=pyreadr.read_r(str(raw/'nouragues_hd.rda'))['NouraguesHD'];d=d[d.H.gt(0)].copy();d['height_bin']=pd.cut(d.H,[0,10,20,30,40,np.inf],right=False,labels=['0–10','10–20','20–30','30–40','40+'])
d['plant_genus']=d.genus.astype('string').str.strip().str.lower();g=d.groupby(['plotId','plant_genus','height_bin'],observed=True,dropna=False).size().rename('sampled_stems').reset_index();g.insert(0,'forest','Nouragues');save(g,'nouragues_measured_tree_heights.csv')
# Manually digitized binary edges, validated against the animal/plant node degrees
# shown in Barbosa (2018), Fig 3 and Table 2. No quantitative link strengths.
edges={'artibeus_fimbriatus':['Cecropia','Piper','Ficus'],
'artibeus_lituratus':['Ficus','Psiguria'],
'artibeus_obscurus':['Cecropia','Piper','Ficus'],
'carollia_perspicillata':['Solanum','Piper','Psiguria','Cucurbitaceae','Unidentified 1'],
'sturnira_lilium':['Unidentified 2','Cecropia','Piper','Solanum'],
'vampyressa_pusilla':['Ficus']}
cb=pd.DataFrame([dict(forest='Carlos_Botelho',bat_key=bat,food=food,food_kind='plant, fruit',taxon_rank='unidentified' if food.startswith('Unidentified') else ('family' if food=='Cucurbitaceae' else 'genus'),source='Barbosa 2018 dissertation Fig. 3 / Table 2',study='Barbosa 2018',locality='Carlos Botelho State Park',period='2016-10 to 2017-09',observed_link=1,matched_vertical_period=False) for bat,foods in edges.items() for food in foods])
assert len(cb)==18 and cb.food.nunique()==8 and sorted(cb.groupby('food').size())==[1,1,1,2,2,3,4,4]
save(cb,'carlos_botelho_fruit_genus_links.csv')
# All external raw hashes, no raw copyrighted PDF redistributed.
rawpaths=['whisper_amazon.pdf','ppbio_alitonus.html','leiser_acoustic.csv','molossus_s2.xls','nouragues_seedfall_web.tsv','nouragues_trees.rda','nouragues_hd.rda','paracou_trees.rda','carlos_botelho_diet.pdf']
save(pd.DataFrame([dict(file=x,bytes=(raw/x).stat().st_size,sha256=hashlib.sha256((raw/x).read_bytes()).hexdigest()) for x in rawpaths]),'raw_sha256.csv')
print('GEDI',g.shape, 'harmonic',len(h), 'acoustic summaries',len(ac),'seedfall',len(seed))

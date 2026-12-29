"""Exploratory strict documented food-taxon overlap (not an availability-conditioned diet model).
Use exactly the parent external location exclusion and stature-qualified study units.
No-zero species/forest missingness: require at least 2 exact documented food taxa in independent local resource candidate pool.
Separate from centroid-based primary; positive-only diet data cannot imply unsupported taxa are rejected.
"""
from pathlib import Path
import re,unicodedata,sys,hashlib
import numpy as np,pandas as pd
from scipy.special import ndtr
P=Path(__file__).resolve().parent;O=P/'outputs';Q=P.parent/'forest31_3dsdm_v1';I=Q/'inputs';B=P.parent/'forest31_macro_bridge_v1'
def name(x):
 s=' '.join(unicodedata.normalize('NFKD',str(x)).encode('ascii','ignore').decode().lower().replace('_',' ').split())
 return s if re.fullmatch('[a-z-]+ [a-z-]+',s) and s.split()[1] not in ['sp','spp','cf','aff'] else None
def normal(s):return re.sub('[^a-z0-9]','',unicodedata.normalize('NFKD',str(s)).lower())
if len(sys.argv)>1:
 raw=Path(sys.argv[1]);bpath=Path(sys.argv[2]) if len(sys.argv)>2 else P.parent/'continuous_fruit_niche_v1/diet_links.csv.gz'
 rec=pd.read_csv(I/'food_source_receipts.csv')
 for p,s in [(raw,'ATLANTIC Frugivory'),(bpath,'B64C positive diet subset')]:assert hashlib.sha256(p.read_bytes()).hexdigest()==rec[rec.source.eq(s)].sha256.iloc[0]
 a=pd.read_csv(bpath);a=a[a.region.eq('New')].copy();a['source_group']='B64C';a['bat_key']=a.bat;a['plant']=a.plant.map(name);a=a[['source_group','study','unit','lat','lon','bat_key','plant','locality']]
 b=pd.read_csv(raw,encoding='latin1',low_memory=False);b=b[b.Frug_Order.eq('Chiroptera')&b['Type of Interaction'].eq('Mutualistic')&b.Precision.eq('preciso')].copy();b['bat_key']=b.Frugivore_Species.map(name).str.replace(' ','_');b['plant']=b.Plant_Species.map(name);b=b.rename(columns={'Latitude':'lat','Longitude':'lon','Study reference':'study','Study_Location':'locality'});b['source_group']='ATLANTIC';b['unit']=b.study+'|'+b.lat.astype(str)+'|'+b.lon.astype(str);b=b[a.columns]
 d=pd.concat([a,b],ignore_index=True).dropna(subset=['bat_key','plant','lat','lon','study','unit']).drop_duplicates(['source_group','unit','bat_key','plant'])
 f=pd.read_csv(B/'outputs/forest31_coverage.csv').dropna(subset=['lat','lon'])
 coords=np.radians(f[['lat','lon']].to_numpy(float));ll=np.radians(d[['lat','lon']].to_numpy(float));da=ll[:,None,0]-coords[None,:,0];do=ll[:,None,1]-coords[None,:,1];dist=6371*2*np.arcsin(np.sqrt(np.clip(np.sin(da/2)**2+np.cos(ll[:,None,0])*np.cos(coords[None,:,0])*np.sin(do/2)**2,0,1)));d['nearest_forest_km']=dist.min(axis=1)
 tokens=['paracou','nouragues','madreselva','riodoce','salto morato','saltomorato','morro do elefante','carlos botelho','carlosbotelho','paranapiacaba','catuaba','caparu','guaribas','rio itaya','rioitaya','guanacharacal','guacharacal','pinkaiti','morro sao pedro','dzibilchaltun','pedras grandes','pedrasgrandes','bdffp','amana']
 d=d[d.nearest_forest_km.gt(25)&~d.locality.map(normal).map(lambda s:any(normal(t) in s for t in tokens))].copy();assert len(d)==1751
 d['unit']=d.study.map(normal)+'|'+d.lat.round(2).astype(str)+'|'+d.lon.round(2).astype(str)
 d=d.drop_duplicates(['unit','bat_key','plant'])
 targets=pd.read_csv(O/'external_food_profiles.csv').query("scope=='stature19'").bat_key
 u=pd.read_csv(I/'diet_training_units.csv').query("mode=='stature'");u=u[u.bat_key.isin(targets)]
 d=d.merge(u[['bat_key','unit']],on=['bat_key','unit'],validate='many_to_one');assert len(d[['bat_key','unit']].drop_duplicates())==len(u)
 assert d.nearest_forest_km.min()>25
 host=d.groupby(['bat_key','plant']).agg(units=('unit','nunique'),min_distance_km=('nearest_forest_km','min')).reset_index();host.to_csv(P/'inputs/external_documented_food_taxa.csv.gz',index=False,compression={'method':'gzip','mtime':0})
else:
 host=pd.read_csv(P/'inputs/external_documented_food_taxa.csv.gz')
 u=pd.read_csv(I/'diet_training_units.csv').query("mode=='stature'");u=u[u.bat_key.isin(host.bat_key)]
 assert host.min_distance_km.gt(25).all() and not host.duplicated(['bat_key','plant']).any()
R=pd.read_csv(I/'fruit_resource_candidates.csv.gz')
S=pd.read_csv(O/'column_summary.csv.gz').query("scope=='stature19' and model=='external_diet'")
columns=[];summary=[]
def cdf(v,h,sd):
 if v<=0:return np.zeros(len(h))
 if np.isinf(v):return np.ones(len(h))
 return ndtr((np.log(v)-np.log(h))/sd)
for r in S.itertuples():
 z=R[(R.forest==r.forest)&(R.resource_panel==r.panel)].dropna(subset=['log_stature'])
 known=host[host.bat_key.eq(r.bat_key)]
 k=z[z.plant.isin(known.plant)]
 n=len(k);meta=dict(forest=r.forest,bat_key=r.bat_key,panel=r.panel,documented_food_taxa=len(known),exact_local_food_taxa=n,exact_local_food_fraction=n/len(known),local_resource_taxa=len(z),matched_observed=r.parent_matched_observed,climate_score=r.climate_score)
 if n<2:
  summary.append(dict(**meta,eligible=False,identity_upper=np.nan));continue
 w=k.weight.to_numpy(float,copy=True);w/=w.sum();h=.8*k.h.to_numpy(float);sd=k.sigma.to_numpy(float)
 rel=np.r_[np.linspace(0,r.rh99,9),np.inf];ab=np.array([0,5,10,15,20,30,40,np.inf])
 rm=np.diff(np.stack([cdf(v,h,sd) for v in rel]),axis=0)@w
 summary.append(dict(**meta,eligible=True,identity_upper=rm[4:].sum()))
 for typ,edges in [('relative',rel),('absolute',ab)]:
  mass=np.diff(np.stack([cdf(v,h,sd) for v in edges]),axis=0)@w;assert np.isclose(mass.sum(),1)
  for j,m in enumerate(mass):columns.append(dict(forest=r.forest,bat_key=r.bat_key,panel=r.panel,bin_type=typ,bin_id=j,height_lo_m=edges[j],height_hi_m=edges[j+1],conditional_mass=m,climate_score=r.climate_score,climate_layer_score=r.climate_score*m))
T=pd.DataFrame(summary);T.to_csv(O/'food_identity_support.csv.gz',index=False,compression={'method':'gzip','mtime':0});pd.DataFrame(columns).to_csv(O/'food_identity_columns.csv.gz',index=False,compression={'method':'gzip','mtime':0})
M=pd.read_csv(O/'matched_capture_rows.csv.gz').query("scope=='stature19'")
q=M.merge(T[T.eligible][['forest','bat_key','panel','identity_upper','exact_local_food_taxa']],on=['forest','bat_key','panel'],validate='one_to_one')
rows=[]
for panel,a in q.groupby('panel'):
 for typ in ['external_diet','identity_upper','uniform_resource']:
  for g in ['forest','bat_key']:
   z=a[a.groupby(g).forest.transform('size').gt(1)];x=z[typ]-z.groupby(g)[typ].transform('mean');y=z.upper_share-z.groupby(g).upper_share.transform('mean');w=1/z.groupby(g).forest.transform('size');den=sum(w*x*x)
   rows.append(dict(panel=panel,model=typ,contrast=g,rows=len(a),forests=a.forest.nunique(),species=a.bat_key.nunique(),contrast_rows=len(z),groups=z[g].nunique(),beta=sum(w*x*y)/den if den>1e-10 else np.nan))
pd.DataFrame(rows).to_csv(O/'food_identity_matched_effects.csv',index=False)
print('documented food taxa',len(host),host.plant.nunique(),'external study units',len(u))
print(T.groupby('panel').agg(projected=('eligible','sum'),candidate=('eligible','size')).to_string())
print(pd.DataFrame(rows).query("panel=='presence_union_15km'").to_string(index=False))

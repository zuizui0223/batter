"""Build one-row-per-extant-MDD-species macro matrix, exact local source snapshots."""
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
import hashlib, re
import numpy as np
import pandas as pd
from rasterio.io import MemoryFile
from rasterio.warp import reproject, Resampling
P=Path(__file__).resolve().parent; I=P/'inputs'; O=P/'outputs'; O.mkdir(exist_ok=True)
def rd(n): return pd.read_csv(I/n,low_memory=False)
def save(d,n): d.to_csv(O/n,index=False,compression={'method':'gzip','mtime':0} if n.endswith('.gz') else None)
def key(n): return re.sub(r'\s+','_',str(n).strip().lower()) if pd.notna(n) else ''
S=rd('species.csv.gz').query('extinct==0').copy()
assert S.accepted_key.is_unique and len(S)==1476
S=S.set_index('accepted_key'); K=set(S.index)
N=rd('species_names.csv.gz')
allowed=['accepted name','unique historical synonym','reviewed synonym','spelling variant']
N=N[N.how.isin(allowed)&N.accepted_key.isin(K)].assign(n=lambda x:x.name_in_source.map(key))
alias=N.groupby('n').accepted_key.agg(lambda x:tuple(sorted(set(x)))).to_dict()
def resolve(n):
 k=key(n)
 if k in K:return k,'exact'
 v=alias.get(k,())
 return (v[0],'reviewed_alias') if len(v)==1 else ('','ambiguous_alias' if len(v)>1 else 'missing')
z=ZipFile(I/'PHYLACINE_1.2.1.zip'); assert z.testzip() is None
syn=pd.read_csv(z.open('Data/Taxonomy/Synonymy_table_valid_species_only.csv'),low_memory=False)
syn=syn[syn['Order.1.2'].eq('Chiroptera')].copy()
maps=[]
for _,r in syn.iterrows():
 nm=r['Binomial.1.2']; k,kind=resolve(nm)
 if not k and kind=='missing':
  opts=set()
  for gc,sc in [('Genus.1.1','Species.1.1'),('Genus.1.0','Species.1.0'),('EltonTraits.1.0.Genus','EltonTraits.1.0.Species'),('IUCN.2016.3.Genus','IUCN.2016.3.Species')]:
   if pd.notna(r[gc]) and pd.notna(r[sc]):
    a,_=resolve(str(r[gc])+'_'+str(r[sc]))
    if a:opts.add(a)
  if len(opts)==1:k=next(iter(opts));kind='phylacine_source_synonym'
  elif len(opts)>1:kind='conflicting_source_synonyms'
 maps.append(dict(phylacine_name=nm,accepted_key=k,match=kind))
M=pd.DataFrame(maps)
dup=M.accepted_key.ne('')&M.accepted_key.duplicated(False)
M.loc[dup,'match']='many_to_one_withheld';M.loc[dup,'accepted_key']=''
save(M,'range_name_audit.csv');print('range mapping',M.match.value_counts().to_dict(),flush=True)
members=set(z.namelist())
sel=M[M.accepted_key.ne('')].copy()
# Open reference grid, then area-average climate from 10 arcmin into equal-area range grid.
ref='Data/Ranges/Current/'+sel.iloc[0].phylacine_name+'.tif'
with MemoryFile(z.read(ref)) as m:
 with m.open() as r: profile=r.profile; shape=(r.height,r.width); grid_crs=r.crs; trans=r.transform
wc=ZipFile(I/'wc2.1_10m_bio.zip'); assert wc.testzip() is None
env={}
for v in [1,4,12,15,5,6]:
 with MemoryFile(wc.read(f'wc2.1_10m_bio_{v}.tif')) as m:
  with m.open() as r:
   a=np.full(shape,np.nan,dtype=np.float64)
   reproject(rasterio_source:=r.read(1),a,src_transform=r.transform,src_crs=r.crs,src_nodata=r.nodata,dst_transform=trans,dst_crs=grid_crs,dst_nodata=np.nan,resampling=Resampling.average)
   if v==4:a=a/100
   if v==12:a=np.log1p(np.where(a>=0,a,np.nan))
   env[v]=a
assert np.nanmin(env[1])>-80 and np.nanmax(env[1])<60
core=[1,4,12,15]; common=np.logical_and.reduce([np.isfinite(env[v]) for v in core])
clim=[]
for r in sel.itertuples():
 name='Data/Ranges/Current/'+r.phylacine_name+'.tif'
 rec=dict(accepted_key=r.accepted_key,phylacine_name=r.phylacine_name,range_match=r.match,range_cells=0,climate_cells=0)
 if name in members:
  with MemoryFile(z.read(name)) as m:
   with m.open() as q:
    assert (q.height,q.width)==shape and q.transform==trans and q.crs==grid_crs
    a=q.read(1)
  present=a==1; valid=present&common; rec.update(range_cells=int(present.sum()),climate_cells=int(valid.sum()))
  if valid.any():
   for v,arr in env.items():
    b=arr[valid&np.isfinite(arr)]
    if len(b):
     lo,med,hi=np.quantile(b,[.05,.5,.95]); rec.update({f'bio{v}_mean':b.mean(),f'bio{v}_q05':lo,f'bio{v}_q50':med,f'bio{v}_q95':hi,f'bio{v}_width':hi-lo})
 clim.append(rec)
C=pd.DataFrame(clim).set_index('accepted_key')
assert C.index.is_unique
# First exact tree, range mapped species only; Brownian covariance from path sharing.
f=z.open('Data/Phylogenies/Complete_phylogeny.nex')
translate={}; tree=None; started=False
for line in f:
 l=line.decode().strip()
 if l.upper().startswith('TRANSLATE'):started=True;continue
 if started:
  if l==';':started=False;continue
  m=re.fullmatch(r'(\d+)\s+([^,;]+)[,;]?',l)
  if m:translate[m[1]]=m[2].strip()
 if l.upper().startswith('TREE '):
  tree=l[l.index('('):];break
assert tree and len(translate)>=5800
species_order=list(C.index); index={v:i for i,v in enumerate(C.phylacine_name)}
tokens=re.findall(r'[^\s(),:;]+|[(),:;]',tree); pos=0
def parse():
 global pos
 if tokens[pos]=='(':
  pos+=1; ch=[parse()]
  while tokens[pos]==',':pos+=1;ch.append(parse())
  assert tokens[pos]==')';pos+=1
  if tokens[pos] not in [':',',',')',';']:pos+=1
  tips=np.concatenate(ch) if ch else np.array([],dtype=int)
 else:
  nm=translate.get(tokens[pos],tokens[pos]);pos+=1
  tips=np.array([index[nm]],dtype=int) if nm in index else np.array([],dtype=int)
 length=0.
 if tokens[pos]==':':pos+=1;length=float(tokens[pos]);pos+=1
 if len(tips):cov[np.ix_(tips,tips)]+=length
 return tips
cov=np.zeros((len(index),len(index)));tips=parse();assert tokens[pos]==';' and len(tips)==len(index)
assert (np.diag(cov)>0).all() and np.allclose(cov,cov.T)
D=np.sqrt(cov.diagonal());cor=cov/D[:,None]/D[None,:]
np.savez_compressed(O/'phylo_cor.npz',accepted_key=np.array(species_order,dtype='U'),cor=cor)
# Audited source trait values and measured digit total overlays.
T=rd('traits.csv.gz').set_index('accepted_key')
B=rd('trait_basis.csv.gz');V=rd('trait_values.csv.gz')
assert not B.duplicated(['accepted_key','trait']).any()
Mtx=S[['name','family','genus','realm','iucn']].join(C).join(T[['foraging_group','foraging_stratum_coded','tree_fruit_share','tree_fruit_records']])
traitcols=['mass_g','forearm_mm','aspect_ratio','wing_loading_N_m2','peak_frequency_khz','call_bandwidth_khz','call_duration_ms']
for c in traitcols:
 b=B[B.trait.eq(c)].set_index('accepted_key').basis
 v=V[V.trait.eq(c)&V.estimated.eq(0)&V.value.gt(0)]
 Mtx[c+'_basis']=b
 Mtx[c+'_raw_source_n']=v.groupby('accepted_key').source.nunique()
 Mtx[c+'_compiled']=T[c]
 Mtx[c]=T[c].where(T[c].gt(0)&b.reindex(T.index).isin(['median of measured sources','value used in the synthesis'])&T.index.isin(v.accepted_key))
 if c in ['peak_frequency_khz','call_bandwidth_khz','call_duration_ms']:Mtx.loc[Mtx.family.eq('Pteropodidae'),c]=np.nan
tot=rd('total_traits.csv').query("dataset=='union_total'").set_index('key')
assert tot.index.is_unique
Mtx['digit3_mm']=np.exp(tot.t3*np.log(1.1));Mtx['digit5_mm']=np.exp(tot.t5*np.log(1.1))
Mtx['digit_basis']=np.where(Mtx.index.isin(tot.index),'audited_complete_total','')
Mtx.loc[Mtx.index.isin(tot[tot.ct_only.eq(1)].index),'digit_basis']='adult_CT_only'
Mtx.loc[Mtx.index.isin(tot[tot.both_sources.eq(1)].index),'digit_basis']='total_and_adult_CT'
a=rd('target_audit.csv').query('new_complete and not old_complete').set_index('key')
assert len(a)==6 and not a.index.intersection(tot.index).size
for c,n in [('digit3_mm','new_D3_mm'),('digit5_mm','new_D5_mm')]:Mtx.loc[a.index,c]=a[n]
Mtx.loc[a.index,'digit_basis']='PR156_new_measured'
Mtx['digit_ratio']=Mtx.digit3_mm/Mtx.digit5_mm
Mtx['digit_ratio_compiled']=T.digit3_over_digit5
# Keep complete, unique ten-category Elton source; ABC primary; D1/D2 as flagged sensitivity.
diet=['diet_invertebrate_pct','diet_vert_endo_pct','diet_vert_ecto_pct','diet_fish_pct','diet_vert_unknown_pct','diet_scavenge_pct','diet_fruit_pct','diet_nectar_pct','diet_seed_pct','diet_plantother_pct']
E=V[V.source.str.startswith('EltonTraits 1.0',na=False)&V.trait.isin(diet)]
audit=[];rows=[]
for (k,n),g in E.groupby(['accepted_key','name_original'],dropna=False):
 if k not in K:continue
 check=not g.trait.duplicated().any() and set(g.trait)==set(diet) and len(g.note.unique())==1 and np.isfinite(g.value).all() and g.value.between(0,100).all() and abs(g.value.sum()-100)<1e-6
 audit.append(dict(accepted_key=k,name_original=n,status='complete' if check else 'invalid'))
 if check:rows.append(dict(accepted_key=k,name_original=n,diet_certainty=g.note.iloc[0],diet_estimated=bool(g.estimated.any()),**g.set_index('trait').value.to_dict()))
E=pd.DataFrame(rows);dups=E.accepted_key.duplicated(False)
E.loc[dups,'diet_certainty']='ambiguous_taxon_withheld'
save(pd.DataFrame(audit),'diet_source_audit.csv')
E=E[~dups].set_index('accepted_key')
Mtx=Mtx.join(E.rename(columns={'name_original':'elton_name'}))
X=Mtx[diet].to_numpy()/100
with np.errstate(invalid='ignore',divide='ignore'):
 Mtx['diet_effective_categories']=np.exp(-np.where(X>0,X*np.log(X),0).sum(1))
Mtx.loc[Mtx[diet].isna().any(axis=1),'diet_effective_categories']=np.nan
Mtx['diet_primary']=Mtx.diet_certainty.eq('certainty ABC')&Mtx.diet_estimated.eq(False)&Mtx[diet].notna().all(axis=1)
Mtx['diet_vertebrates_pct']=Mtx[[diet[i] for i in [1,2,3,4,5]]].sum(axis=1,min_count=5)
# Documented item identities and source/study proxies; missing means unobserved.
F=rd('food_links.csv.gz');F=F[F.accepted_key.isin(K)&F.food.notna()].copy()
F['item']=F.food.astype(str).str.strip().str.lower()
F['evidence_unit']=F.study.fillna(F.source).fillna('unknown')
F['kind']=np.select([F.food_kind.str.startswith('plant',na=False),F.food_kind.str.contains('insect|arthropod|arachnid',case=False,na=False)],['plant','arthropod'],default='other')
Mtx['documented_food_labels']=F.groupby('accepted_key').item.nunique()
Mtx['documented_food_evidence_units']=F.groupby('accepted_key').evidence_unit.nunique()
for kind in ['plant','arthropod']:
 Mtx['documented_'+kind+'_labels']=F[F.kind.eq(kind)].groupby('accepted_key').item.nunique()
Mtx['climate_primary']=Mtx.climate_cells.ge(10)
Mtx['complete_climate_diet']=Mtx.climate_primary&Mtx.diet_primary
Mtx['range_coverage_fraction']=Mtx.climate_cells/Mtx.range_cells.replace(0,np.nan)
Mtx=Mtx.reset_index();save(Mtx,'global_species_matrix.csv.gz');save(C.reset_index(),'climate_summary.csv.gz')
receipts=[]
for filename in ['species.csv.gz','species_names.csv.gz','traits.csv.gz','trait_basis.csv.gz','trait_values.csv.gz','food_links.csv.gz','total_traits.csv','target_audit.csv','measurement_totals.csv','PHYLACINE_1.2.1.zip','wc2.1_10m_bio.zip']:
 f=I/filename; receipts.append(dict(file=f.name,bytes=f.stat().st_size,sha256=hashlib.sha256(f.read_bytes()).hexdigest()))
save(pd.DataFrame(receipts),'input_receipts.csv')
print('PASS matrix',len(Mtx),'climate>=10',Mtx.climate_primary.sum(),'diet ABC',Mtx.diet_primary.sum(),'joint',Mtx.complete_climate_diet.sum(),'D3+D5',Mtx.digit3_mm.notna().sum(),flush=True)

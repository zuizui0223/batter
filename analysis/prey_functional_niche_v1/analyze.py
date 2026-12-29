from pathlib import Path
import pandas as pd,numpy as np,re,zipfile,itertools,hashlib
from scipy.stats import spearmanr
from scipy.spatial.distance import cdist
P=Path(__file__).resolve().parent; R=P.parents[1]; DB=R/'database/tables'; rng=np.random.default_rng(20261229)
def save(x,n):x.to_csv(P/n,index=False)
def key(x):
 if pd.isna(x):return None
 x=str(x).strip().lower()
 m=re.fullmatch(r'([a-z]+) ([a-z]+(?:-[a-z]+)?)',x)
 return x if m and m[2] not in {'sp','spp','cf','aff','indet','unknown','nov','species','morphospecies'} else None
def sci(x):
 if pd.isna(x):return None
 m=re.match(r'^([A-Za-z]+ [a-z]+(?:-[a-z]+)?)(?:\s|$)',str(x).strip())
 return key(m[1]) if m else None
# Source traits: do not redistribute full noncommercial archive.
z=zipfile.ZipFile(P/'nw_europe_arthropods.zip');t=pd.read_csv(z.open('taxon.txt'),sep='\t');t['prey']=t.scientificName.map(sci)
m=pd.read_csv(z.open('measurementorfacts.txt'),sep='\t');q=pd.read_csv(z.open('description.txt'),sep='\t')
assert len(t)==4874 and t.prey.notna().all() and t.prey.is_unique
ix=m.pivot(index='id',columns='measurementType',values='measurementValue')
dy=q[q.type.eq('Diurnality')].set_index('id').description
T=t.set_index('id').join(ix[['Body_size','Dispersal_ability']]).join(dy.rename('diel'))
T['size']=T.groupby('order').Body_size.rank(pct=True,method='average')
T['dispersal']=T.Dispersal_ability; T['night']=T.diel.map({'nocturnal':1.,'diurnal':0.,'cathemeral':0.})
T['night_strict']=T.diel.map({'nocturnal':1.,'diurnal':0.})
T['lep_logmm']=np.log(T.Body_size.where(T.order.eq('Lepidoptera')&T.Body_size.gt(0)))
T=T.reset_index().set_index(['prey','order'])
A=pd.read_csv(P/'animaltraits_arthropod_mass.csv.gz',low_memory=False);A['prey']=A.species.map(key);A['logmass']=np.log(A['body mass']*1e6)
Am=A[A.prey.notna()&A.logmass.notna()].groupby(['prey','order']).logmass.median()
# Base diet: exact taxon names with source study-country, DNA feces only.
f=pd.read_csv(DB/'food_links.csv.gz',low_memory=False)
b=f[f.food_kind.eq('pest insect, DNA extraction from faeces')&f.accepted_key.notna()&f.study.notna()&f.country.notna()].copy()
b=b[~b.study.str.contains(r'Andriollo|Bourlat|O.Rourke|Morales|Bullington|Seidensticker|Zhu et al\.',case=False,regex=True,na=False)]
b['order']=b.food.str.extract(r'\(([^()]+)\)$')[0];b['prey']=b.food.str.replace(r'\s*\([^()]+\)$','',regex=True).map(key);b['bat']=b.accepted_key;b['source']='BatPest';b['unit']=b.study+'|'+b.country
B=b[['source','study','country','unit','bat','prey','order']].dropna().drop_duplicates()
europe={'Spain','Portugal','France','Germany','Finland','UK','Southern Europe','Italy','Sweden','Latvia','Belgium','Czech Republic','Portugal and Germany'}
B['europe']=B.country.isin(europe)
# Previously verified original sample tables from distinct studies, with exact prey names only.
I=pd.read_csv(P/'input_pr165_diets.csv.gz');I['source']='original_PR165';I['country']=I.study.map({'Andriollo2021_Plecotus':'France/Switzerland (study region)','Bourlat2023_Nyctalus':'Germany','NH2022':'USA','Rwanda2023':'Rwanda'});I['unit']=I.study;I['bat']=I.accepted_key;I['prey']=I.prey.map(key);I['europe']=I.study.isin(['Andriollo2021_Plecotus','Bourlat2023_Nyctalus'])
M=pd.read_csv(P/'input_pr168_montana.csv.gz');M=M[M.primary].copy();M['source']='original_PR168';M['study']='Morales2026_Montana';M['country']='USA';M['unit']=M.study+'|'+M.cluster;M['prey']=M.prey_species.map(key);M['europe']=False
C=pd.read_csv(P/'input_pr168_china.csv.gz');C=C[C.foo.gt(0)].copy();C['source']='original_PR168';C['study']='Zhu2024_China';C['country']='China';C['unit']=C.study;C['prey']=C.taxon.map(key);C['europe']=False
cols=['source','study','country','unit','bat','prey','order','europe']
L=pd.concat([B,I[cols],M[cols],C[cols]],ignore_index=True).dropna(subset=['bat','prey','order']).drop_duplicates(cols)
L['id']=L.prey+'|'+L.order
# only exact source order matches; no same-string cross-order assignments.
L=L.join(T[['size','dispersal','night','night_strict','lep_logmm']],on=['prey','order']);L['animal_logmass']=Am.reindex(pd.MultiIndex.from_frame(L[['prey','order']])).to_numpy()
L['genus']=L.bat.str.split('_').str[0]
Tr=pd.read_csv(DB/'traits.csv.gz').set_index('accepted_key');F=pd.read_csv(DB/'species.csv.gz').set_index('accepted_key').family
trcols=['digit3_over_digit5','peak_frequency_khz','mass_g']
Tr=Tr[trcols].where(Tr[trcols].gt(0)).apply(np.log);Tr.columns=['finger','peak','mass'];Tr['family']=F
Tr['low_duty']=~Tr.family.isin(['Rhinolophidae','Hipposideridae','Rhinonycteridae'])&~Tr.index.isin(['pteronotus_parnellii','pteronotus_alitonus','pteronotus_rubiginosus','pteronotus_mesoamericanus','pteronotus_portoricensis'])
features=['size','dispersal','night','lep_logmm','night_strict','animal_logmass']
base=['source','study','country','unit','bat','europe','genus']
counts=L.groupby(base).agg(total=('id','nunique')).reset_index(); allp=[]
for e in features:
 x=L[L[e].notna()].groupby(base).agg(matched=('id','nunique'),value=(e,'mean')).reset_index()
 a=counts.merge(x,on=base,how='left');a['matched']=a.matched.fillna(0);a['coverage']=a.matched/a.total;a['endpoint']=e;allp.append(a)
profiles=pd.concat(allp,ignore_index=True).join(Tr,on='bat');save(profiles,'profiles.csv')
# Audit coverage by source and endpoint, all recorded exact-name links.
r=[]
for (src,eu),g in L.groupby(['source','europe']):
 for e in features:
  d=g[g[e].notna()];r.append([src,eu,e,len(g),g.prey.nunique(),g.bat.nunique(),g.study.nunique(),len(d),d.prey.nunique(),d.bat.nunique(),d.study.nunique()])
save(pd.DataFrame(r,columns=['source','europe','endpoint','all_links','all_prey','all_bats','all_studies','matched_links','matched_prey','matched_bats','matched_studies']),'coverage.csv')
# Order-only: separate source types, OTUs not species; morphology comparison uses exact names only.
# Compare order distributions for same exact species-name base lists; no mixing with NH OTUs.
O=L.groupby(['unit','study','bat','source','europe','order']).id.nunique().rename('links').reset_index()
save(O,'order_incidence.csv')
# Primary and secondary subsets, one trait profile per bat x study-country.
def prep(e,eu=True,minn=3,cov=.25,mult=True,low=False,complete=False):
 a=profiles[(profiles.endpoint==e)&(profiles.matched>=minn)&(profiles.coverage>=cov)].copy()
 if eu:a=a[a.europe]
 if low:a=a[a.low_duty.eq(True)]
 if complete:a=a.dropna(subset=['finger','peak','mass','family'])
 if mult:a=a[a.groupby('unit').bat.transform('size')>=2]
 return a.reset_index(drop=True)
def dist(a,e):
 ly=L[L[e].notna()];ss=ly.groupby(['unit','bat']).id.apply(set).to_dict()
 sets=[ss[(u,b)] for u,b in zip(a.unit,a.bat)]
 U=sorted(set().union(*sets)); X=np.array([[x in s for x in U] for s in sets],bool)
 D=cdist(X,X,metric='jaccard'); V=abs(a.value.to_numpy()[:,None]-a.value.to_numpy())
 # corresponding order composition for same matched sets
 orderlist=sorted(set(ly.order)); Xo=np.array([[sum(k.endswith('|'+o) for k in s)/len(s) for o in orderlist] for s in sets])
 O=cdist(Xo,Xo,metric='cityblock')/2
 return D,V,O
def pairs(a):
 p=[]
 for bat,g in a.groupby('bat'):
  for i,j in itertools.combinations(g.index,2):
   if a.loc[i,'study']!=a.loc[j,'study']:p.append((i,j,bat))
 return pd.DataFrame(p,columns=['i','j','bat'])
def avg(p,z,mask):
 if not mask.any():return np.nan
 ix=p['code'].to_numpy()[mask]; nn=np.bincount(ix); ss=np.bincount(ix,weights=z[mask]); return (ss[nn>0]/nn[nn>0]).mean()
def pv(x,obs,tail='lower'):
 x=np.array(x);x=x[np.isfinite(x)]
 if not len(x) or not np.isfinite(obs):return np.nan
 return (1+np.sum(x<=obs+1e-12))/(len(x)+1) if tail=='lower' else (1+np.sum(abs(x)>=abs(obs)-1e-12))/(len(x)+1)
def conserve(a,e,name,null='unit',B=1999):
 if len(a)<3:return []
 p=pairs(a)
 if len(p)==0:return []
 p['code']=pd.factorize(p.bat)[0]; i,j=p.i.to_numpy(),p.j.to_numpy();D,V,O=dist(a,e)
 d,v,o=D[i,j],V[i,j],O[i,j];all_=np.ones(len(p),bool)
 groups=[np.array(q,int) for q in a.groupby(['unit']+(['genus'] if null=='genus' else [])).indices.values() if len(q)>1]
 scopes={'all':all_,'disjoint':d>=1-1e-10}
 obs={s:(avg(p,d,u),avg(p,v,u),avg(p,o,u),int(u.sum()),int(p.loc[u,'bat'].nunique())) for s,u in scopes.items()}
 draw={s:[] for s in scopes}
 for _ in range(B):
  x=np.arange(len(a))
  for g in groups:x[g]=rng.permutation(g)
  dd,vv=D[x[i],x[j]],V[x[i],x[j]]
  for s,u in [('all',all_),('disjoint',dd>=1-1e-10)]:draw[s].append([avg(p,dd,u),avg(p,vv,u)])
 rows=[]
 for s,(ad,av,ao,n,k) in obs.items():
  zz=np.array(draw[s]); valid=np.isfinite(zz).all(1);zz=zz[valid]
  if n<1 or not len(zz):continue
  mu=zz.mean(0)
  rows.append([name,e,null,s,len(a),a.unit.nunique(),a.bat.nunique(),sum(map(len,groups)),n,k,ad,av,ao,*mu,1-av/mu[1] if mu[1]>0 else np.nan,pv(zz[:,0],ad),pv(zz[:,1],av),len(zz)])
 return rows
cc=[]
for e in ['size','dispersal','night','lep_logmm','night_strict']:
 a=prep(e)
 cc+=conserve(a,e,'primary' if e in ['size','dispersal','night'] else 'endpoint_sensitivity')
 if e in ['size','dispersal','night']:
  cc+=conserve(a,e,'primary','genus')
  cc+=conserve(prep(e,eu=False),e,'global')
  cc+=conserve(prep(e,minn=5,cov=.5),e,'strict')
  cc+=conserve(prep(e,mult=False),e,'includes_single_unit')
cn=['panel','endpoint','null','scope','profiles','units','bats','mutable_profiles','pairs','repeated_bats','tax_jaccard','functional_difference','order_tv','null_tax','null_function','functional_reduction','p_tax','p_function','draws']
C0=pd.DataFrame(cc,columns=cn)
def holm(p):
 p=np.asarray(p,float);v=np.full(len(p),np.nan);ids=np.flatnonzero(np.isfinite(p));order=ids[np.argsort(p[ids])];v[order]=np.minimum(1,np.maximum.accumulate(p[order]*(len(order)-np.arange(len(order))))) if len(order) else [];return v
s=C0.panel.eq('primary')&C0['null'].eq('unit')&C0.scope.eq('all');C0.loc[s,'holm_function']=holm(C0.loc[s,'p_function'])
save(C0,'conservation.csv')
# Study-fixed slopes, equal study weights. Standardize predator log traits across its species.
def fit(a,pc=None):
 X=a[['finger','peak','mass']].to_numpy() if pc is None else pc
 # PC rows standardized once on observed unique species distribution (preserved by label swap)
 y=a.value.to_numpy();w=1/a.groupby('unit').bat.transform('size').to_numpy();X=X.copy();y=y.copy()
 for g in a.groupby('unit').indices.values():
  X[g]-=X[g].mean(0);y[g]-=y[g].mean()
 X=X*np.sqrt(w[:,None]);y=y*np.sqrt(w)
 if np.linalg.matrix_rank(X)<3:return np.full(3,np.nan)
 return np.linalg.lstsq(X,y,rcond=None)[0]
def slopes(a,e,name,B=1999):
 if len(a)<6 or a.unit.nunique()<2 or a.bat.nunique()<6:return []
 bats=a.drop_duplicates('bat').set_index('bat'); X=bats[['finger','peak','mass']].to_numpy();X=(X-X.mean(0))/X.std(0)
 ix=bats.index.get_indexer(a.bat);groups=bats.groupby('family').indices;obs=fit(a,X[ix])
 if not np.isfinite(obs).all():return []
 # Precompute the identical within-study-centering/weight transform for permutation loop.
 A_=np.eye(len(a)); w=1/a.groupby('unit').bat.transform('size').to_numpy()
 for g in a.groupby('unit').indices.values():A_[np.ix_(g,g)]-=1/len(g)
 A_=A_*np.sqrt(w[:,None]); Y_=A_@a.value.to_numpy()
 zz=[]
 for _ in range(B):
  z=np.arange(len(bats))
  for g in groups.values():z[g]=rng.permutation(g)
  xx=A_@X[z[ix]]; zz.append(np.linalg.lstsq(xx,Y_,rcond=None)[0] if np.linalg.matrix_rank(xx)==3 else np.full(3,np.nan))
 zz=np.array(zz)
 delstudy=[];delgen=[]
 for k in a.unit.unique():
  s=a.unit.ne(k);delstudy.append(fit(a[s].reset_index(drop=True),X[ix[s]]))
 for k in a.genus.unique():
  s=a.genus.ne(k);d=a[s].copy();d=d[d.groupby('unit').bat.transform('size')>=2];delgen.append(fit(d.reset_index(drop=True),X[ix[d.index]]))
 ds=np.array(delstudy);dg=np.array(delgen)
 out=[]
 for j,t in enumerate(['finger','peak','mass']):
  x=zz[:,j]
  out.append([name,e,t,len(a),a.unit.nunique(),a.bat.nunique(),bats.family.nunique(),sum(len(g) for g in groups.values() if len(g)>1),obs[j],pv(x,obs[j],'abs'),np.nanmin(ds[:,j]),np.nanmax(ds[:,j]),np.nanmin(dg[:,j]),np.nanmax(dg[:,j])])
 return out
SL=[]
for e in ['size','dispersal','night','lep_logmm','night_strict']:
 for name,kw in [('primary' if e in ['size','dispersal','night'] else 'endpoint_sensitivity',dict()),('all_duty',dict(low=False)),('strict',dict(minn=5,cov=.5)),('global',dict(eu=False))] if e in ['size','dispersal','night'] else [('endpoint_sensitivity',dict())]:
  kw=dict(low=True,complete=True)|kw
  SL+=slopes(prep(e,**kw),e,name)
S0=pd.DataFrame(SL,columns=['panel','endpoint','trait','profiles','units','bats','families','mutable_bats','beta','p_family_shuffle','delete_study_min','delete_study_max','delete_genus_min','delete_genus_max'])
s=S0.panel.eq('primary');S0.loc[s,'holm']=holm(S0.loc[s,'p_family_shuffle']);save(S0,'slopes.csv')
# Descriptive broad climate/observed-height bridge. Equal study unit weights within bat; no inference.
clim=pd.read_csv(R/'analysis/trait_three_niches_v1/results/species.csv.gz',index_col=0)
bridge=[];bd=[]
for e in ['size','dispersal','night','lep_logmm']:
 a=prep(e,mult=False);g=a.groupby('bat').agg(value=('value','mean'),units=('unit','nunique')).join(clim[['cold','rain','season','height','hw','forests','finger','peak','mass','family']]);g['endpoint']=e;bd.append(g.reset_index())
 for c in ['cold','rain','season','height','finger','peak','mass']:
  for label,d in [('all',g),('repeat_study',g[g.units>=2])]:
   d=d.dropna(subset=[c,'value'])
   if len(d)>=3:bridge.append([e,label,c,len(d),d.family.nunique(),spearmanr(d.value,d[c]).statistic if d.value.nunique()>1 and d[c].nunique()>1 else np.nan])
save(pd.concat(bd,ignore_index=True),'macro_bridge_profiles.csv');save(pd.DataFrame(bridge,columns=['endpoint','cohort','axis','bats','families','rho']),'macro_bridge.csv')
# Mass gate: truly independent arthropod mass observations too sparse for macro inference.
a=prep('animal_logmass',eu=False,mult=False);print('animal mass supported profiles',len(a),'bats',a.bat.nunique())
print('raw exact links',len(L),'bats',L.bat.nunique(),'study',L.study.nunique(),'prey species',L.prey.nunique())
print('coverage',pd.read_csv(P/'coverage.csv').to_string(index=False))
print('conservation',C0.to_string(index=False))
print('slopes',S0.to_string(index=False))
print('bridge',pd.read_csv(P/'macro_bridge.csv').to_string(index=False))

from pathlib import Path
import pandas as pd,numpy as np,itertools
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
P=Path(__file__).resolve().parent;R=P.parents[1];rng=np.random.default_rng(20261229);B=1999
def save(d,n):d.to_csv(P/n,index=False,compression={'method':'gzip','mtime':0} if n.endswith('.gz') else None)
def holm(p):
 p=np.asarray(p,float);out=np.full(len(p),np.nan);ix=np.flatnonzero(np.isfinite(p));o=ix[np.argsort(p[ix])];out[o]=np.minimum(1,np.maximum.accumulate(p[o]*(len(o)-np.arange(len(o))))) if len(o) else [];return out
def pv(x,o,tail):
 x=np.asarray(x);x=x[np.isfinite(x)]
 return (1+np.sum(x<=o+1e-12))/(len(x)+1) if tail=='lower' else (1+np.sum(abs(x)>=abs(o)-1e-12))/(len(x)+1)
def hav(a,b,c,d):
 a,b,c,d=np.radians([a,b,c,d]);return 6371*2*np.arcsin(np.sqrt(np.clip(np.sin((c-a)/2)**2+np.cos(a)*np.cos(c)*np.sin((d-b)/2)**2,0,1)))
L=pd.read_csv(P/'diet_links.csv.gz');endpoints=['plant_height_m','fruit_width_mm','seed_width_mm','manu_height_m','manu_width_mm'];L['genus']=L.bat.str.split('_').str[0]
base=['region','unit','study','bat','genus'];profiles=[]
for e in endpoints:
 a=L.groupby(base).agg(total=('plant','nunique'),lat=('lat','first'),lon=('lon','first'),locality=('locality','first')).reset_index()
 t=L[L[e].gt(0)].copy();t['logval']=np.log(t[e]);t=t.groupby(base).agg(known=('plant','nunique'),value=('logval','mean')).reset_index()
 a=a.merge(t,on=base,how='left');a['known']=a.known.fillna(0);a['coverage']=a.known/a.total;a['endpoint']=e;profiles.append(a)
Q=pd.concat(profiles,ignore_index=True);save(Q,'profiles.csv.gz')
def prep(e,r,n=3,c=.25,multi=False):
 a=Q[(Q.region==r)&(Q.endpoint==e)&(Q.known>=n)&(Q.coverage>=c)].copy()
 if multi:a=a[a.groupby('unit').bat.transform('size')>=2]
 return a.reset_index(drop=True)
def conserved(a,e,r,lab,kind):
 if len(a)<3:return []
 pp=[]
 for bat,g in a.groupby('bat'):
  for i,j in itertools.combinations(g.index,2):
   if a.loc[i,'study']==a.loc[j,'study']:continue
   if r=='New' and hav(a.loc[i,'lat'],a.loc[i,'lon'],a.loc[j,'lat'],a.loc[j,'lon'])<25:continue
   if r=='Old' and a.loc[i,'locality']==a.loc[j,'locality']:continue
   pp.append((i,j,bat))
 if not pp:return []
 pp=pd.DataFrame(pp,columns=['i','j','bat']);ii,jj=pp.i.to_numpy(),pp.j.to_numpy();code=pd.factorize(pp.bat)[0]
 sets=L[(L.region==r)&L[e].gt(0)].groupby(['unit','bat']).plant.apply(set).to_dict()
 st=[sets[k] for k in zip(a.unit,a.bat)];uni=sorted(set().union(*st));D=cdist(np.array([[p in x for p in uni] for x in st],bool),np.array([[p in x for p in uni] for x in st],bool),metric='jaccard')
 v=a.value.to_numpy();V=abs(v[:,None]-v[None,:])
 g=[np.asarray(k,int) for k in a.groupby(['unit']+(['genus'] if kind=='genus' else [])).indices.values() if len(k)>=2]
 def mean(x,mask):
  if not mask.any():return np.nan
  n=np.bincount(code[mask]);s=np.bincount(code[mask],weights=x[mask]);return (s[n>0]/n[n>0]).mean()
 def vals(p):
  d=D[p[ii],p[jj]];f=V[p[ii],p[jj]];all_=np.ones(len(d),bool)
  return [(mean(d,m),mean(f,m),int(m.sum()),len(set(code[m]))) for m in [all_,d>=.8-1e-10,d>=1-1e-10]]
 obs=vals(np.arange(len(a))); draws=[]
 for _ in range(B):
  z=np.arange(len(a))
  for k in g:z[k]=rng.permutation(k)
  draws.append(vals(z))
 draws=np.asarray(draws,float);out=[]
 for k,sc in enumerate(['all','high_turnover','disjoint']):
  o=obs[k];z=draws[:,k,:2];z=z[np.isfinite(z).all(1)]
  if not len(z) or not np.isfinite(o[1]):continue
  nt,nf=z.mean(0);out.append([r,e,lab,kind,sc,len(a),a.unit.nunique(),a.bat.nunique(),sum(map(len,g)),o[2],o[3],o[0],nt,o[1],nf,1-o[1]/nf if nf else np.nan,pv(z[:,1],o[1],'lower'),len(z)])
 return out
rr=[]
for r,es in [('New',endpoints),('Old',['plant_height_m'])]:
 for e in es:
  for n,c,lab in [(3,.25,'primary'),(5,.5,'strict')]:
   a=prep(e,r,n,c,True)
   rr+=conserved(a,e,r,lab,'unit')
   if lab=='primary':rr+=conserved(a,e,r,lab,'genus')
C=pd.DataFrame(rr,columns=['region','endpoint','panel','null','scope','profiles','units','bats','mutable_profiles','pairs','repeat_bats','tax_observed','tax_null','trait_observed','trait_null','reduction','p','draws'])
t=C.region.eq('New')&C.endpoint.isin(endpoints[:3])&C.panel.eq('primary')&C['null'].eq('unit')&C.scope.eq('all');C.loc[t,'holm']=holm(C.loc[t,'p']);save(C,'conservation.csv')
# Diet species portfolios equal unit weights; broad local data separate.
pp=[]
for r,es in [('New',endpoints),('Old',['plant_height_m'])]:
 for e in es:
  for n,c,lab in [(3,.25,'primary'),(5,.5,'strict')]:
   a=prep(e,r,n,c);p=a.groupby('bat').agg(value=('value','mean'),units=('unit','nunique'),avg_coverage=('coverage','mean')).reset_index();p['region']=r;p['endpoint']=e;p['panel']=lab;pp.append(p)
S=pd.concat(pp,ignore_index=True)
T=pd.read_csv(R/'database/tables/traits.csv.gz').set_index('accepted_key')
for k,v in [('mass','mass_g'),('finger','digit3_over_digit5'),('peak','peak_frequency_khz')]:S[k]=S.bat.map(np.log(T[v].where(T[v]>0)))
S['genus']=S.bat.str.split('_').str[0];save(S,'species_portfolios.csv')
# separate empirical captured height; aggregation identical to parent QC except include Pteropodidae.
V=pd.read_csv(R/'analysis/complete_v1/inputs/surveys.csv'); K=pd.read_csv(R/'analysis/new_sources_v1/inputs/keys.csv').drop_duplicates('taxon_key').set_index('taxon_key').accepted_key;V['bat']=V.taxon_key.map(K).fillna(V.taxon_key)
V=V[(V.method=='capture')&(V.landscape_id!='Greensboro')&V.n.notna()&V.q.notna()&V.origin.notna()&~V.origin.str.contains('effort unknown',case=False,na=False)&~(V.landscape_id.eq('Madre_Selva')&~V.panel_id.str.contains('pooled',na=False))].copy()
V['k']=V.n*V.q
V=V.groupby(['landscape_id','bat'])[['n','k']].sum().reset_index().rename(columns={'landscape_id':'forest'})
V=V[V.n>=5].copy();V['upper']=V.k/V.n
save(V,'capture_profiles.csv')
def mult(a):return a[a.groupby('forest').bat.transform('size')>=2].reset_index(drop=True)
def slope(a,controls):
 cols=['value']+controls
 w=1/a.groupby('forest').bat.transform('size').to_numpy()
 sp=a.drop_duplicates('bat').set_index('bat');ix=sp.index.get_indexer(a.bat)
 z=sp[cols].to_numpy();sd=z.std(0)
 if np.any(sd<1e-12):return None
 z=(z-z.mean(0))/sd
 # remove forest fixed effects, equal total weight per forest.
 M=np.eye(len(a))
 for j in a.groupby('forest').indices.values():M[np.ix_(j,j)]-=1/len(j)
 A=M*np.sqrt(w[:,None]);y=A@a.upper.to_numpy()
 def fit(Z):
  if np.linalg.matrix_rank(Z)<Z.shape[1]:return np.nan
  return np.linalg.lstsq(Z,y,rcond=None)[0][0]
 obs=fit(A@z[ix]);groups=sp.groupby('genus').indices
 if not np.isfinite(obs):return None
 zz={k:[] for k in ['all','genus']}
 for k in zz:
  for _ in range(B):
   p=np.arange(len(sp))
   if k=='all':p=rng.permutation(p)
   else:
    for g in groups.values():p[g]=rng.permutation(g)
   X=z.copy();X[:,0]=z[p,0];zz[k].append(fit(A@X[ix]))
 # same scaling and forest centering after deletion
 def deleted(col):
  b=[]
  for j in a[col].unique():
   sel=a[col].ne(j);d=mult(a[sel].copy())
   if len(d)<5:continue
   X=z[sp.index.get_indexer(d.bat)].copy();Y=d.upper.to_numpy().copy()
   ww=1/d.groupby('forest').bat.transform('size').to_numpy()
   for g in d.groupby('forest').indices.values():X[g]-=X[g].mean(0);Y[g]-=Y[g].mean()
   X*=np.sqrt(ww[:,None]);Y*=np.sqrt(ww)
   if np.linalg.matrix_rank(X)==X.shape[1]:b.append(np.linalg.lstsq(X,Y,rcond=None)[0][0])
  return (min(b),max(b)) if b else (np.nan,np.nan)
 # descriptive within-genus same-forest dyads: equal dyad aggregation
 j=[]
 for fo,g in a.groupby('forest'):
  for ge,h in g.groupby('genus'):
   for l,m in itertools.combinations(h.sort_values('bat').itertuples(),2):
    j.append((l.bat,m.bat,np.sign(l.value-m.value)*np.sign(l.upper-m.upper)))
 jd=pd.DataFrame(j,columns=['one','two','concordance'])
 conc=jd.groupby(['one','two']).concordance.mean().mean() if len(jd) else np.nan
 return [len(a),a.forest.nunique(),len(sp),sp.genus.nunique(),sum(len(g) for g in groups.values() if len(g)>1),obs,pv(zz['all'],obs,'abs'),pv(zz['genus'],obs,'abs'),np.mean(zz['genus']),*deleted('forest'),*deleted('genus'),len(jd),conc]
rows=[];cases=[]
for (r,e,lab),p in S.groupby(['region','endpoint','panel']):
 a=mult(V.merge(p,on='bat',how='inner'));cases.append(a)
 for ctr,name in [([], 'raw'),(['mass'],'mass'),(['mass','finger','peak'],'full')]:
  d=mult(a.dropna(subset=['value']+ctr))
  if d.bat.nunique()<6 or d.forest.nunique()<3:continue
  v=slope(d,ctr)
  if v is not None:rows.append([r,e,lab,name,*v])
W=pd.DataFrame(rows,columns=['region','endpoint','panel','controls','records','forests','bats','genera','mutable_bats','beta','p_all','p_genus','genus_null_mean','delete_forest_min','delete_forest_max','delete_genus_min','delete_genus_max','same_genus_pairs','same_genus_concordance'])
t=W.region.eq('New')&W.endpoint.isin(endpoints[:2])&W.panel.eq('primary')&W.controls.eq('mass');W.loc[t,'holm']=holm(W.loc[t,'p_genus']);save(W,'capture_associations.csv')
save(pd.concat(cases,ignore_index=True),'bridge_cases.csv.gz')
# predator traits within diet unit: simple joint log mass, finger, peak within units, equal units.
# This is independent of capture association; Pteropodidae not forced into acoustic predictor model.
rows=[]
for r,es in [('New',endpoints),('Old',['plant_height_m'])]:
 for e in es:
  a=prep(e,r,3,.25,True).merge(S[(S.region==r)&(S.endpoint==e)&(S.panel=='primary')][['bat','mass','finger','peak']],on='bat',how='left')
  for cn in [['mass'],['mass','finger','peak']]:
   d=a.dropna(subset=cn).copy();d=d[d.groupby('unit').bat.transform('size')>=2].reset_index(drop=True)
   if d.bat.nunique()<6 or d.unit.nunique()<3:continue
   sp=d.drop_duplicates('bat').set_index('bat');ix=sp.index.get_indexer(d.bat);z=sp[cn].to_numpy();z=(z-z.mean(0))/z.std(0)
   A=np.eye(len(d));w=1/d.groupby('unit').bat.transform('size').to_numpy()
   for g in d.groupby('unit').indices.values():A[np.ix_(g,g)]-=1/len(g)
   A*=np.sqrt(w[:,None]);Y=A@d.value.to_numpy()
   def fit(X):return np.linalg.lstsq(X,Y,rcond=None)[0] if np.linalg.matrix_rank(X)==len(cn) else np.full(len(cn),np.nan)
   obs=fit(A@z[ix]);groups=sp.groupby('genus').indices
   if not np.isfinite(obs).all():continue
   draws=[]
   for _ in range(B):
    j=np.arange(len(sp))
    for g in groups.values():j[g]=rng.permutation(g)
    draws.append(fit(A@z[j[ix]]))
   draws=np.asarray(draws)
   for k,c in enumerate(cn):rows.append([r,e,'+'.join(cn),c,len(d),d.unit.nunique(),len(sp),sum(len(g) for g in groups.values() if len(g)>1),obs[k],pv(draws[:,k],obs[k],'abs')])
Z=pd.DataFrame(rows,columns=['region','endpoint','controls','trait','profiles','units','bats','mutable_bats','beta','p_genus']);save(Z,'diet_trait_associations.csv')
# Climate bridge (descriptive). No vertical evidence assumed from plant maximum height.
Cl=pd.read_csv(R/'analysis/trait_three_niches_v1/results/species.csv.gz',index_col=0)
G=S[S.panel.eq('primary')].join(Cl[['cold','rain','season','height','hw','forests']],on='bat');save(G,'climate_bridge.csv')
rr=[]
for (r,e),a in G.groupby(['region','endpoint']):
 for axis in ['cold','rain','season','height']:
  d=a.dropna(subset=[axis,'value'])
  rr.append([r,e,axis,len(d),spearmanr(d.value,d[axis]).statistic if len(d)>=3 else np.nan])
save(pd.DataFrame(rr,columns=['region','endpoint','axis','bats','rho']),'climate_bridge_summary.csv')
# Same named site source references from prior PR171; none except Morro has contemporaneous diet/capture verified.
f=pd.read_csv(R/'database/tables/food_links.csv.gz');from prepare_key import key
f['plant']=f.food.map(key);f['bat']=f.accepted_key
# trait lookup comes from joined exact link table (limited to covered diet plants).
lookup=L[['plant']+endpoints].drop_duplicates('plant').set_index('plant')
sites=[('SaltoMorato','Salto Morato','doi:10.1002/oik.11609','Supi et al. 2026',False),('Rio_Itaya','Itaya, Peru','itaya_food_appendix4.csv','Itaya appendix 4',False),('RioDoce','Parque Estadual do Rio Doce','seed-dispersal networks (B64C)','Tavares 2007',False),('Morro_do_Elefante','Brazil','seed-dispersal networks, sites outside the earlier list (Fricke and Svenning)','Moraes Weber 2011',True),('Guacharacal','Betanci-Guacamayas','seed-dispersal networks (B64C)','Rios-Blanco 2015',False)]
out=[]
for fo,lo,src,st,con in sites:
 a=f[f.locality.eq(lo)&f.source.eq(src)&f.study.eq(st)&f.plant.notna()&f.bat.notna()].drop_duplicates(['bat','plant']).join(lookup,on='plant')
 for e in endpoints[:3]:
  for bat,d in a.groupby('bat'):
   v=d[e].dropna()
   if len(v)>=3 and len(v)/len(d)>=.25:out.append([fo,bat,e,con,len(d),len(v),np.log(v).mean()])
local=pd.DataFrame(out,columns=['forest','bat','endpoint','same_study_period_verified','total','matched','value']).merge(V,on=['forest','bat'],how='inner')
save(local,'same_location_cases.csv')
print('conservation primary')
print(C[(C.panel=='primary')&(C.scope=='all')].to_string(index=False))
print('bridge primary')
print(W[(W.panel=='primary')&(W.controls=='mass')].to_string(index=False))
print('diet traits',Z.to_string(index=False))
print('same location',local.groupby(['forest','endpoint','same_study_period_verified']).size().to_string())

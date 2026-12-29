from pathlib import Path
import re,hashlib,itertools
import numpy as np,pandas as pd
from scipy.stats import spearmanr
from scipy.spatial.distance import cdist
P=Path(__file__).resolve().parent; R=P.parents[1]; rng=np.random.default_rng(20261229)
GEN=set('artibeus dermanura koopmania enchisthenes uroderma platyrrhinus vampyressa vampyriscus vampyrodes chiroderma mesophylla ectophylla sturnira carollia rhinophylla ametrida sphaeronycteris centurio pygoderma phyllops ardops ariteus stenoderma'.split())
def save(d,n):
 if n in ("primary_diet_pairs.csv","between_species_same_genus_pairs.csv","all_network_profiles.csv"):
  d.to_csv(P/(n+".gz"),index=False,compression={"method":"gzip","mtime":0})
 else:d.to_csv(P/n,index=False)
def plant(s):
 s=str(s).replace('_',' ').strip()
 p=re.match(r'^([A-Z][a-z]+)\s+([a-z][a-z-]+)(?:$|\s)',s)
 if p and p[2] not in ('sp','spp','cf','aff','indet','unknown','morphospecies','nov','spec'):return ' '.join(p.groups())
 return None
f=pd.read_csv(R/'database/tables/food_links.csv.gz',low_memory=False);f['plant']=f.food.map(plant)
z=f[f.source.eq('NeoBat interactions')&f.growth_form.isin(['Tree','Shrub'])&f.plant.notna()]
gf=z.groupby('plant').growth_form.agg(lambda a:a.iloc[0] if a.nunique()==1 else None).dropna()
save(gf.rename('growth_form').reset_index(),'plant_growth_map.csv')
b=f[f.source.str.startswith('seed-dispersal networks',na=False)&f.plant.notna()&f.lat.notna()&f.lon.notna()&f.study.notna()&f.accepted_key.notna()].copy()
b=b[b.accepted_key.str.split('_').str[0].isin(GEN)]
b['network']=b.study+'|'+b.lat.astype(str)+'|'+b.lon.astype(str)
b=b.drop_duplicates(['network','accepted_key','plant']);b['form']=b.plant.map(gf)
b['tree']=b.form.eq('Tree').astype(int);b=b.rename(columns={'accepted_key':'bat'})
q=b.groupby(['network','bat']).agg(study=('study','first'),site=('locality','first'),lat=('lat','first'),lon=('lon','first'),total=('plant','nunique'),known=('form','count'),trees=('tree','sum')).reset_index()
q['share']=q.trees/q.known;q['coverage']=q.known/q.total;q['genus']=q.bat.str.split('_').str[0]
save(q,'all_network_profiles.csv')
sets=b[b.form.notna()].groupby(['network','bat']).plant.apply(set).to_dict()
allsets=b.groupby(['network','bat']).plant.apply(set).to_dict()
def hav(x1,y1,x2,y2):
 a,b,c,d=np.radians([x1,y1,x2,y2]);return 6371*2*np.arcsin(np.sqrt(np.clip(np.sin((c-a)/2)**2+np.cos(a)*np.cos(c)*np.sin((d-b)/2)**2,0,1)))
def prep(n,c):
 a=q[q.known.ge(n)&q.coverage.ge(c)].copy()
 a=a[a.groupby('network').bat.transform('size').ge(2)].reset_index(drop=True)
 tt=sorted(set().union(*(sets[k] for k in zip(a.network,a.bat))))
 X=np.array([[p in sets[k] for p in tt] for k in zip(a.network,a.bat)],bool)
 D=cdist(X,X,metric='jaccard'); T=abs(a.share.to_numpy()[:,None]-a.share.to_numpy())
 # All exact labels, independent sensitivity to classification subset
 uu=sorted(set().union(*(allsets[k] for k in zip(a.network,a.bat))))
 AD=cdist(np.array([[p in allsets[k] for p in uu] for k in zip(a.network,a.bat)],bool),np.array([[p in allsets[k] for p in uu] for k in zip(a.network,a.bat)],bool),metric='jaccard')
 pair=[]
 for bat,g in a.groupby('bat'):
  for i,j in itertools.combinations(g.index,2):
   km=hav(a.loc[i,'lat'],a.loc[i,'lon'],a.loc[j,'lat'],a.loc[j,'lon'])
   if km>=25:pair.append((i,j,bat,km,a.loc[i,'study']==a.loc[j,'study']))
 pp=pd.DataFrame(pair,columns=['i','j','bat','km','same_study'])
 pp['tax_sep']=D[pp.i,pp.j];pp['tax_sep_all']=AD[pp.i,pp.j];pp['func_sep']=T[pp.i,pp.j]
 pp['site1']=a.network.iloc[pp.i].to_numpy();pp['site2']=a.network.iloc[pp.j].to_numpy()
 return a,pp,D,T,AD
def stats(pp,td,fd,mask):
 if not mask.any():return np.nan,np.nan,0,0
 sp,ix=np.unique(pp.bat.to_numpy()[mask],return_inverse=True);nn=np.bincount(ix)
 return (np.bincount(ix,weights=td[mask])/nn).mean(),(np.bincount(ix,weights=fd[mask])/nn).mean(),len(sp),int(mask.sum())
def permrun(a,pp,D,T,kind,lab,draws=1999,exclude_study=False):
 group=['network']+(['genus'] if kind=='genus' else [])
 groups=[np.asarray(ix,int) for ix in a.groupby(group).indices.values() if len(ix)>=2]
 base=(~pp.same_study.to_numpy()) if exclude_study else np.ones(len(pp),bool)
 i=pp.i.to_numpy();j=pp.j.to_numpy();td=D[i,j];fd=T[i,j]
 scopes={'all':np.ones(len(pp),bool),'high_turnover':td>=.8-1e-10,'disjoint':td>=1-1e-10}
 obs={sc:stats(pp,td,fd,base&m) for sc,m in scopes.items()}
 sz={sc:[] for sc in scopes}; values={sc:[] for sc in scopes}
 for _ in range(draws):
  p=np.arange(len(a))
  for g in groups:p[g]=rng.permutation(g)
  dt,df=D[p[i],p[j]],T[p[i],p[j]]
  for sc,m in [('all',base),('high_turnover',base&(dt>=.8-1e-10)),('disjoint',base&(dt>=1-1e-10))]:
   v=stats(pp,dt,df,m);values[sc].append(v[:2]);sz[sc].append(v[2:])
 out=[]
 for sc,o in obs.items():
  v=np.array(values[sc]); v=v[np.isfinite(v).all(1)]
  if not len(v) or not np.isfinite(o[0]):continue
  m=v.mean(0); red=1-np.divide(np.array(o[:2]),m,out=np.full(2,np.nan),where=m!=0)
  # randomization lower tail, conditional high-turnover mask reselected each draw
  out.append([lab,kind,sc,len(a),a.network.nunique(),a.bat.nunique(),sum(map(len,groups)),o[2],o[3],o[0],o[1],m[0],m[1],red[0],red[1],(1+sum(v[:,0]<=o[0]+1e-12))/(len(v)+1),(1+sum(v[:,1]<=o[1]+1e-12))/(len(v)+1),*np.quantile(v[:,1],[.025,.975]),len(v)])
 return out
cols=['panel','null','scope','profiles','networks','bats','mutable_profiles','repeat_bats','pairs','observed_tax','observed_func','null_tax','null_func','tax_reduction','func_reduction','p_tax_lower','p_func_lower','null_func_lo','null_func_hi','draws']
rows=[]
for n,c,name in [(3,.7,'primary'),(2,.5,'relaxed'),(5,.7,'five_plants'),(3,1,'complete')]:
 a,pp,D,T,AD=prep(n,c)
 if len(pp)==0:continue
 rows+=permrun(a,pp,D,T,'network',name)
 if name=='primary':
  rows+=permrun(a,pp,D,T,'genus',name)
  rows+=permrun(a,pp,D,T,'network','primary_exclude_same_study',exclude_study=True)
  pa,pp0,D0,T0,AD0=a.copy(),pp.copy(),D.copy(),T.copy(),AD.copy()
  save(a,'primary_network_profiles.csv');save(pp,'primary_diet_pairs.csv')
  # equal-weight species means; count does not give independent sites
  ss=pp.groupby('bat').agg(pairs=('bat','size'),tax_mean=('tax_sep','mean'),all_tax_mean=('tax_sep_all','mean'),form_mean=('func_sep','mean'),tax_median=('tax_sep','median'),form_median=('func_sep','median'),km_median=('km','median')).reset_index()
  u=a.groupby('bat').agg(networks=('network','nunique'),avg_coverage=('coverage','mean'),mean_tree=('share','mean'),sd_tree=('share','std')).reset_index()
  ss=ss.merge(u,on='bat');save(ss,'species_diet_turnover.csv')
  # delete-one-genus descriptive robustness; no significance claimed
  lg=[]
  for g in sorted(set(ss.bat.str.split('_').str[0])):
   k=ss[ss.bat.str.split('_').str[0].ne(g)];lg.append([g,len(k),k.tax_mean.mean(),k.form_mean.mean()])
  save(pd.DataFrame(lg,columns=['removed_genus','species','mean_tax','mean_form']),'leave_genus_diet.csv')
  # Distance gradient by same species; descriptive forest pairs, no p
  grad=[]
  for bat,h in pp.groupby('bat'):
   if len(h)<3 or h.km.nunique()<3:continue
   grad.append([bat,len(h),spearmanr(h.km,h.tax_sep).statistic if h.tax_sep.nunique()>1 else np.nan,spearmanr(h.km,h.func_sep).statistic if h.func_sep.nunique()>1 else np.nan])
  save(pd.DataFrame(grad,columns=['bat','pairs','rho_km_tax','rho_km_form']),'distance_gradient.csv')
out=pd.DataFrame(rows,columns=cols);save(out,'diet_null_summary.csv')
# vertical cohort: original PR170 input, all methods separate; restrict capture with documented effort source.
s=pd.read_csv(R/'analysis/complete_v1/inputs/surveys.csv')
km=pd.read_csv(R/'analysis/new_sources_v1/inputs/keys.csv').drop_duplicates('taxon_key').set_index('taxon_key').accepted_key
s['bat']=s.taxon_key.map(km).fillna(s.taxon_key)
s=s[(s.method=='capture')&s.n.notna()&s.q.notna()&s.origin.notna()&s.bat.str.split('_').str[0].isin(GEN)].copy()
s=s[~(s.landscape_id.eq('Madre_Selva')&~s.panel_id.str.contains('pooled',na=False))]
s['known_effort']=~s.origin.str.contains('effort unknown',case=False,na=False)
s['up']=s.q*s.n
v=s[s.known_effort].groupby(['landscape_id','bat']).agg(n=('n','sum'),up=('up','sum')).reset_index();v=v[v.n.ge(5)].rename(columns={'landscape_id':'forest'});v['y']=v.up/v.n
save(v,'vertical_profiles.csv')
pairs=[]
for fore,g in v.groupby('forest'):
 g=g.set_index('bat')
 for a,b_ in itertools.combinations(sorted(g.index),2):
  pairs.append([fore,a,b_,g.loc[a,'y']-g.loc[b_,'y']])
vv=pd.DataFrame(pairs,columns=['forest','bat1','bat2','signed'])
rr=[]
for (a,b_),g in vv.groupby(['bat1','bat2']):
 if len(g)<2:continue
 vals=g.signed.to_numpy();signs=0;ch=[]
 for i,j in itertools.combinations(range(len(vals)),2):
  signs+=int(vals[i]*vals[j]>0);ch.append(abs(abs(vals[i])-abs(vals[j])))
 n=len(ch)
 rr.append([a,b_,len(vals),sum(vals>0),sum(vals<0),sum(vals==0),signs/n,np.mean(ch),np.max(abs(vals))-np.min(abs(vals))])
V=pd.DataFrame(rr,columns=['bat1','bat2','forests','positive','negative','ties','same_direction_fraction','mean_abs_gap_change','range_of_gaps'])
save(V,'vertical_pair_stability.csv')
# Relative height plasticity after species+forest additive fits on raw q; descriptive.
a=v[v.groupby('forest').bat.transform('size').ge(3)].copy();a=a[a.groupby('bat').forest.transform('size').ge(3)].copy()
X=np.column_stack([np.ones(len(a)),pd.get_dummies(a.forest,drop_first=True,dtype=float),pd.get_dummies(a.bat,drop_first=True,dtype=float)])
a['resid']=a.y-X@np.linalg.lstsq(X,a.y,rcond=None)[0]
vs=a.groupby('bat').agg(capture_forests=('forest','nunique'),height_resid_sd=('resid','std'),height_resid_abs=('resid',lambda x:abs(x).mean()),mean_y=('y','mean')).reset_index()
z=ss.merge(vs,on='bat');z=z[z.networks.ge(3)&z.capture_forests.ge(3)];save(z,'cross_sample_species_plasticity.csv')
# Named exact place pairs. RioDoce verified Gregorin 2017 and Tavares 2007 same State Park; BCI nominal comparison only.
mappings=[('SaltoMorato','Salto Morato','doi:10.1002/oik.11609','Supi et al. 2026',True),('Rio_Itaya','Itaya, Peru','itaya_food_appendix4.csv','Itaya appendix 4',True),('RioDoce','Parque Estadual do Rio Doce','seed-dispersal networks (B64C)','Tavares 2007',True),('Morro_do_Elefante','Brazil','seed-dispersal networks, sites outside the earlier list (Fricke and Svenning)','Moraes Weber 2011',True),('Guacharacal','Betanci-Guacamayas','seed-dispersal networks (B64C)','Rios-Blanco 2015',True),('BCI','Barro Colorado Island','seed-dispersal networks (B64C)','Kalko BCI zero intx removed',False)]
site=[];audit=[]
for fore,loc,source,study,eff in mappings:
 h=f[f.locality.eq(loc)&f.source.eq(source)&f.study.eq(study)&f.plant.notna()&f.accepted_key.notna()].copy()
 h=h[h.accepted_key.str.split('_').str[0].isin(GEN)].drop_duplicates(['accepted_key','plant'])
 h['form']=h.plant.map(gf);h['tree']=h.form.eq('Tree').astype(int)
 dd=h.groupby('accepted_key').agg(total=('plant','size'),known=('form','count'),tree=('tree','sum')).reset_index().rename(columns={'accepted_key':'bat'})
 dd['coverage']=dd.known/dd.total;dd['tree_share']=dd.tree/dd.known
 c=s[s.landscape_id.eq(fore)].groupby('bat').agg(n=('n','sum'),upper=('up','sum')).reset_index()
 c['y']=c.upper/c.n
 dd=dd.merge(c,on='bat',how='inner');dd['forest']=fore;dd['known_effort']=eff;dd['eligible']=dd.known.ge(3)&dd.coverage.ge(.5)&dd.n.ge(5);site.append(dd)
 audit.append([fore,source,study,eff,len(dd),int(dd.eligible.sum()),'same 2005 study (Weber 2011); other comparisons location only' if fore=='Morro_do_Elefante' else 'exact site/reserve; period not verified'])
L=pd.concat(site,ignore_index=True);save(L,'local_matched_cases.csv');save(pd.DataFrame(audit,columns=['forest','diet_source','diet_study','known_effort','matched_bats','eligible_bats','scope']),'local_location_audit.csv')
lm=[]
for eff,lab in [(True,'known_effort'),(False,'including_BCI')]:
 a=L[L.eligible&(L.known_effort if eff else True)].copy()
 for bat,g in a.groupby('bat'):
  for x,y in itertools.combinations(g.itertuples(),2):
   lm.append([lab,bat,x.forest,y.forest,y.tree_share-x.tree_share,y.y-x.y])
save(pd.DataFrame(lm,columns=['panel','bat','forest1','forest2','delta_tree_share','delta_upper_share']),'local_within_bat_changes.csv')
# exact parent artifacts
inputs=['database/tables/food_links.csv.gz','analysis/complete_v1/inputs/surveys.csv','analysis/new_sources_v1/inputs/keys.csv','database/tables/sites.csv.gz','database/tables/sources.csv.gz']
(P/'PARENT_SHA256SUMS').write_text(''.join(f'{hashlib.sha256((R/n).read_bytes()).hexdigest()}  {n}\n' for n in inputs))
print('Source, classified plants:',len(gf),'B64C networks',q.network.nunique(),'bat species',q.bat.nunique(),'links',len(b),'classified',b.form.notna().sum(),'profiles',len(q))
print(out.to_string(index=False));print('Species summaries',ss.to_string(index=False))
print('Vertical',len(v),v.forest.nunique(),v.bat.nunique(),v.n.sum(),'pairs',len(V),'mean rank consistency',V.same_direction_fraction.mean(),'consistent dyads',sum(V.same_direction_fraction==1),'median mean gap change',V.mean_abs_gap_change.median())
print('Cross-sample overlap',len(z));print(z.to_string(index=False))
print('matched',L.to_string(index=False));print(pd.DataFrame(lm,columns=['panel','bat','forest1','forest2','delta_tree_share','delta_upper_share']).to_string(index=False))
# Exploratory follow-up after locked primary result: different species but same
# genus, across separate network units; equal genus, no artificial dyad independence.
gg=[]
for genus,g in pa.groupby('genus'):
 for i,j in itertools.combinations(g.index,2):
  if pa.loc[i,'bat']==pa.loc[j,'bat'] or pa.loc[i,'network']==pa.loc[j,'network']:continue
  km_=hav(pa.loc[i,'lat'],pa.loc[i,'lon'],pa.loc[j,'lat'],pa.loc[j,'lon'])
  if km_>=25:gg.append([i,j,genus,km_,pa.loc[i,'study']==pa.loc[j,'study']])
gg=pd.DataFrame(gg,columns=['i','j','bat','km','same_study'])
gg['tax_sep']=D0[gg.i,gg.j];gg['func_sep']=T0[gg.i,gg.j]
save(gg.rename(columns={'bat':'genus'}),'between_species_same_genus_pairs.csv')
G=pd.DataFrame(permrun(pa,gg,D0,T0,'network','different_species_same_genus'),columns=cols)
G=G.rename(columns={'repeat_bats':'repeat_genera'});save(G,'between_species_same_genus_null.csv')
# Delete focal genus from the comparison, and REMOVE its diet profiles from eligible
# networks before rerunning the null (not just dropping its dyads).
lg=[]
for genus in sorted(set(pa.genus)):
 a=pa[pa.genus.ne(genus)].copy();a=a[a.groupby('network').bat.transform('size').ge(2)]
 idx=a.index.to_numpy(); lut={i:j for j,i in enumerate(idx)};p=pp0[pp0.i.isin(idx)&pp0.j.isin(idx)].copy()
 if not len(p):continue
 p['i']=p.i.map(lut);p['j']=p.j.map(lut);a=a.reset_index(drop=True)
 z=permrun(a,p,D0[np.ix_(idx,idx)],T0[np.ix_(idx,idx)],'network','without_'+genus,999)
 lg.extend(z)
L0=pd.DataFrame(lg,columns=cols);save(L0,'delete_genus_null.csv')
# Paired normalized contrast of functional vs taxonomic stability; same permutation,
# same primary dyad and species weights; calibrate on jointly sampled null.
groups=[np.asarray(ix,int) for ix in pa.groupby('network').indices.values()]
i,j=pp0.i.to_numpy(),pp0.j.to_numpy()
obs=np.array(stats(pp0,D0[i,j],T0[i,j],np.ones(len(pp0),bool))[:2])
draw=[]
for _ in range(4999):
 x=np.arange(len(pa))
 for g in groups:x[g]=rng.permutation(g)
 draw.append(stats(pp0,D0[x[i],x[j]],T0[x[i],x[j]],np.ones(len(pp0),bool))[:2])
draw=np.array(draw);mu=draw.mean(0);red=1-obs/mu;dred=(1-draw/mu)
dc=red[1]-red[0];p=(1+sum((dred[:,1]-dred[:,0])>=dc-1e-12))/(len(draw)+1)
save(pd.DataFrame([dict(observed_tax=obs[0],observed_func=obs[1],null_tax=mu[0],null_func=mu[1],tax_reduction=red[0],func_reduction=red[1],difference=dc,p_upper=p,draws=len(draw))]),'paired_function_vs_tax_contrast.csv')
pd.DataFrame(draw,columns=['tax','function']).to_csv(P/'joint_null_draws.csv.gz',index=False,compression={'method':'gzip','mtime':0})
print('GENUS DIFFERENT SPECIES');print(G.to_string(index=False));print('DELETE GENUS');print(L0[L0.scope.eq('all')][['panel','repeat_bats','func_reduction','p_func_lower']].to_string(index=False));print('JOINT DIFFERENCE',dc,p)
# Recurrent genus strategy within each observed diet-network, equal local genus means.
M=pa.groupby(['network','genus']).share.mean().unstack()
C=[]
for x,y in itertools.combinations(sorted(M.columns),2):
 d=(M[x]-M[y]).dropna()
 if len(d)>=3:C.append([x,y,len(d),float(d.mean()),int((d>0).sum()),int((d<0).sum()),int((d==0).sum())])
save(pd.DataFrame(C,columns=['genus1','genus2','networks','mean_tree_share_gap','positive','negative','ties']).sort_values('networks',ascending=False),'within_network_genus_contrasts.csv')
# Separate genus-specific contributions, post-hoc descriptive; no multiplicity claims.
L=[]
for ge in sorted(set(pp0.bat.str.split('_').str[0])):
 pp=pp0[pp0.bat.str.split('_').str[0].eq(ge)].copy();L.extend(permrun(pa,pp,D0,T0,'network',ge,999))
save(pd.DataFrame(L,columns=cols),'genus_specific_null.csv')

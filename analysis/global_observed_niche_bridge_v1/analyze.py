import warnings
warnings.filterwarnings('ignore',category=RuntimeWarning)
from pathlib import Path
import pandas as pd,numpy as np,itertools
from scipy.stats import spearmanr
BASE=Path('../global_functional_niche_atlas_v1') if Path('../global_functional_niche_atlas_v1').exists() else Path('../global_macro')
RES=Path('../global_resource_niche_v1') if Path('../global_resource_niche_v1').exists() else Path('../global_resource')
m=pd.read_csv(BASE/'outputs/global_species_matrix.csv.gz').rename(columns={'accepted_key':'bat'})
m['guild']=np.select([m.diet_certainty.eq('certainty ABC')&m.diet_fruit_pct.ge(70),m.diet_certainty.eq('certainty ABC')&m.diet_invertebrate_pct.ge(70)],['fruit','insect'],default='other')
for c,c2 in [('mass','mass_g'),('DIII','digit3_mm'),('DV','digit5_mm'),('peak','peak_frequency_khz')]:m[c]=np.log(m[c2].where(m[c2]>0))
clim=['bio1_mean','bio4_mean','bio12_mean','bio15_mean']
m.loc[~m.climate_primary,clim]=np.nan
v=pd.read_csv('outputs/vertical_profiles.csv.gz').merge(m,on='bat',validate='many_to_one')
a=pd.read_csv('outputs/food_axes.csv')
p=pd.read_pickle('inputs/food_profiles.pkl')
r=pd.read_csv(RES/'outputs/species_resource_profiles.csv.gz').query("gate=='primary'")
specs=[]
for name,g in a.groupby('food_panel'):
 guild='fruit' if name.startswith('plant') else 'insect'
 specs.append((name,guild,g[['bat','food_PC1','food_PC2','food_PC3']],['food_PC1','food_PC2','food_PC3'],'composition'))
for (ds,metric),g in r.groupby(['dataset','metric']):
 if metric not in ['log_fruit_width_mm','tree_or_palm','log_length_mm']:continue
 specs.append((ds+':'+metric,('fruit' if g.domain.iloc[0]=='plant' else 'insect'),g[['bat','mean']].rename(columns={'mean':'resource'}),['resource'],'resource'))
# fit on panel-centered variables, same complete cases for all nested models
def standardize(d,cols):
 u=d.drop_duplicates('bat');mu=u[cols].mean();sd=u[cols].std(ddof=0)
 return (d[cols]-mu)/sd.where(sd>1e-12)
def panel_fit(d,base,extra,ycol='upper_share'):
 cols=base+extra
 x=standardize(d,cols)
 if not np.isfinite(x.to_numpy()).all():return None
 Z=x.assign(y=d[ycol])
 Z=Z-Z.groupby(d.unit).transform('mean')
 # each forest total weight 1: observations within a forest share equal weight.
 w=1/np.sqrt(d.groupby('landscape_id').bat.transform('size').to_numpy())
 X=Z[cols].to_numpy()*w[:,None]; Y=Z[['y']].to_numpy()*w[:,None]
 rank=np.linalg.matrix_rank(X)
 if rank!=len(cols) or d.bat.nunique()-rank<5:return None
 beta=np.linalg.lstsq(X,Y,rcond=None)[0].ravel();rss=float(np.sum((Y-X@beta[:,None])**2)); sst=float(np.sum(Y**2))
 if sst<=1e-12:return None
 reduced={}
 for block,remove in {'digits':['DIII','DV'],'peak':['peak'],'DIII':['DIII'],'DV':['DV'],'food':[c for c in extra if c.startswith('food_') or c=='resource'],'climate':clim}.items():
  ix=[i for i,c in enumerate(cols) if c not in remove]
  if len(ix)==len(cols):continue
  X0=X[:,ix]; e=Y-X0@np.linalg.lstsq(X0,Y,rcond=None)[0] if len(ix) else Y
  r0=float(np.sum(e**2));reduced[block]=1-rss/r0 if r0>1e-12 else np.nan
 return cols,beta,rss,sst,reduced,np.linalg.cond(X),rank
def prepare(d,cols):
 d=d.dropna(subset=cols+['upper_share']).copy()
 return d[d.groupby('unit').bat.transform('nunique')>=2].reset_index(drop=True)
def fit_record(d,base,extra,meta,robust=True):
 d=prepare(d,base+extra); row=dict(meta,rows=len(d),species=d.bat.nunique(),forests=d.landscape_id.nunique(),panels=d.unit.nunique())
 if row['species']<12 or row['forests']<3:
  return dict(row,status='insufficient_overlap')
 ans=panel_fit(d,base,extra)
 if ans is None:return dict(row,status='rank_or_df_failure')
 cols,b,rss,sst,pr,cond,rank=ans
 row.update(status='exploratory',rank=rank,condition=cond,within_R2=1-rss/sst)
 row.update({'beta_'+c:z for c,z in zip(cols,b)})
 row.update({'partial_R2_'+c:z for c,z in pr.items()})
 if robust:
  for group in ['landscape_id','genus']:
   slopes=[]
   for val in d[group].unique():
    h=prepare(d[d[group]!=val],base+extra)
    x=panel_fit(h,base,extra) if h.bat.nunique()>=12 and h.landscape_id.nunique()>=3 else None
    if x is not None:slopes.append(x[1])
   row['loo_'+group+'_valid']=len(slopes);row['loo_'+group+'_total']=d[group].nunique()
   if slopes:
    z=np.stack(slopes)
    for c in ['DIII','DV','peak','resource','food_PC1']:
     if c in cols:
      i=cols.index(c);row['loo_'+group+'_'+c+'_same_sign']=np.mean(np.sign(z[:,i])==np.sign(b[i]))
      row['loo_'+group+'_'+c+'_min']=z[:,i].min();row['loo_'+group+'_'+c+'_max']=z[:,i].max()
 return row
R=[]; M=[]; D=[]; dyads=[]
for threshold in [5,10]:
 for method in ['capture','acoustic']:
  for name,guild,food,fcols,kind in specs:
   g=v[(v.n>=threshold)&v.method.eq(method)&v.guild.eq(guild)].merge(food,on='bat',validate='many_to_one')
   meta=dict(threshold=threshold,method=method,guild=guild,food=name)
   for sub in ['all']+(['aerial','animal_glean'] if guild=='insect' else []):
    h=g if sub=='all' else g[g.foraging_group.eq(sub)]
    base=['mass']+clim; extra=['DIII','DV','peak']+fcols
    rec=fit_record(h,base,extra,dict(meta,mode=sub,adjust='climate_mass'));R.append(rec)
    if sub=='all':
     # less restrictive same-tier model, assess need for full climate block vs rank/coverage
     R.append(fit_record(h,['mass'],extra,dict(meta,mode=sub,adjust='mass_only')))
     # same full cohort family factor sensitivity (if enough support)
     h=prepare(h,base+extra)
     if len(h):
      dummies=pd.get_dummies(h.family,prefix='fam',drop_first=True,dtype=float);h=pd.concat([h,dummies],axis=1);R.append(fit_record(h,base+list(dummies.columns),extra,dict(meta,mode=sub,adjust='climate_mass_family'),False))
     # same-forest pair ecology, not restricted to traits for food association
     hg=g.dropna(subset=fcols); mat=None
     if kind=='composition':
      q=p[p.food_panel.eq(name)].pivot(index='accepted_key',columns='prey_label',values='study_equal_weight_share').fillna(0)
      mat=np.sqrt(q)
     # pairwise food / height on same cohort (also include climate, traits if finite)
     for unit,u in hg.groupby('unit'):
      for (_,i),(_,j) in itertools.combinations(u.iterrows(),2):
       rec2=dict(meta,unit=unit,forest=i.landscape_id,bat1=i.bat,bat2=j.bat,height_gap=abs(i.upper_share-j.upper_share),food_gap=float(np.linalg.norm(mat.loc[i.bat]-mat.loc[j.bat])/np.sqrt(2)) if mat is not None else abs(i.resource-j.resource))
       for c in ['DIII','DV','peak','mass']:rec2[c+'_gap']=abs(i[c]-j[c])
       # use standardized climate means across primary atlas species (no panel refit)
       sd=m[clim].std();rec2['climate_gap']=float(np.linalg.norm((i[clim].astype(float)-j[clim].astype(float))/sd))
       dyads.append(rec2)
   # multivariate same-species trait vs climate, fine food and relative vertical (full overlap descriptive).
   h=prepare(g,['mass']+clim+['DIII','DV','peak']+fcols)
   if h.bat.nunique()>=12:
    h['yv']=h.upper_share-h.groupby('unit').upper_share.transform('mean')
    y=h.groupby(['bat','landscape_id']).yv.mean().groupby('bat').mean()
    u=h.drop_duplicates('bat').set_index('bat').loc[y.index]; 
    # unique species family dummies, mass and intercept
    cols=['mass','DIII','DV','peak'];X0=(u[cols]-u[cols].mean())/u[cols].std(ddof=0)
    if X0.isna().any().any():continue
    for fam in [False,True]:
     Z=np.column_stack([np.ones(len(u)),X0[['mass']].to_numpy(),pd.get_dummies(u.family,drop_first=True,dtype=float).to_numpy() if fam else np.empty((len(u),0)),X0[['DIII','DV','peak']].to_numpy()])
     if np.linalg.matrix_rank(Z)!=Z.shape[1] or len(u)-Z.shape[1]<5:continue
     Yfood=np.sqrt(p[p.food_panel.eq(name)].pivot(index='accepted_key',columns='prey_label',values='study_equal_weight_share').fillna(0).loc[u.index].to_numpy()) if kind=='composition' else u[fcols].to_numpy()
     Yclim=((u[clim]-u[clim].mean())/u[clim].std()).to_numpy()
     for domain,Y in [('height',y.to_numpy()[:,None]),('food',Yfood),('climate',Yclim)]:
      rss=float(np.sum((Y-Z@np.linalg.lstsq(Z,Y,rcond=None)[0])**2))
      rr=dict(meta,n=len(u),forests=h.landscape_id.nunique(),family=fam,domain=domain)
      for b,rem in [('digits',[-3,-2]),('peak',[-1]),('DIII',[-3]),('DV',[-2])]:
       Z0=Z[:,[i for i in range(Z.shape[1]) if i-Z.shape[1] not in rem]]
       r0=float(np.sum((Y-Z0@np.linalg.lstsq(Z0,Y,rcond=None)[0])**2));rr['partial_R2_'+b]=1-rss/r0 if r0>1e-12 else np.nan
      M.append(rr)
rr=pd.DataFrame(R);rr.to_csv('outputs/within_panel_models.csv',index=False)
pd.DataFrame(M).to_csv('outputs/common_species_domain_blocks.csv',index=False)
dy=pd.DataFrame(dyads);dy.to_csv('outputs/panel_dyads.csv.gz',index=False,compression={'method':'gzip','mtime':0})
for keys,g in dy.groupby(['threshold','method','guild','food','forest','unit']):
 for c in ['food_gap','climate_gap','DIII_gap','DV_gap','peak_gap','mass_gap']:
  q=g[[c,'height_gap']].dropna()
  if len(q)<6 or q[c].nunique()<2 or q.height_gap.nunique()<2:continue
  D.append(dict(zip(['threshold','method','guild','food','forest','unit'],keys),variable=c,pairs=len(q),rho=spearmanr(q[c],q.height_gap).statistic))
d=pd.DataFrame(D);d.to_csv('outputs/panel_distance_correlations.csv',index=False)
f=d.groupby(['threshold','method','guild','food','variable','forest']).rho.mean().reset_index()
s=f.groupby(['threshold','method','guild','food','variable']).rho.agg(forests='size',mean='mean',median='median',positive=lambda x:(x>0).sum(),negative=lambda x:(x<0).sum()).reset_index();s.to_csv('outputs/forest_distance_summary.csv',index=False)
# Three-layer diagnostics. Limit to explicit native rank, count, effort, and accepted species.
raw=pd.read_csv('inputs/layer_records.csv.gz',low_memory=False)
g=raw[raw.tier.isin(['A+','A2'])&raw.n_layers.eq(3)&raw.primary_representation.eq(1)&raw.method.isin(['capture','acoustic'])&raw.accepted_key.isin(m.bat)].copy()
keys=['source_id','landscape_id','panel','period','method','accepted_key'];g[keys]=g[keys].fillna('')
L=[]
for key,q in g.groupby(keys):
 if len(q)!=3 or set(q.layer_rank)!={0,1,2} or q.name_original.nunique()!=1 or not q.effort.gt(0).all() or not q['count'].ge(0).all() or q['count'].sum()<=0:continue
 q=q.sort_values('layer_rank');z=q['count'].to_numpy()/q.effort.to_numpy();z=z/z.sum()
 L.append(dict(zip(keys,key),n=q['count'].sum(),p0=z[0],p1=z[1],p2=z[2],center=z@[0,.5,1],breadth=np.exp(-np.sum(z[z>0]*np.log(z[z>0])))/3,unit='|'.join(map(str,key[:-1]))))
l=pd.DataFrame(L);l.to_csv('outputs/native_three_layer_profiles.csv',index=False)
P=[]
for unit,u in l[l.n>=5].groupby('unit'):
 for (_,i),(_,j) in itertools.combinations(u.iterrows(),2):
  cd=abs(i.center-j.center);bd=abs(i.breadth-j.breadth)
  P.append(dict(unit=unit,forest=i.landscape_id,method=i.method,bat1=i.accepted_key,bat2=j.accepted_key,center_gap=cd,breadth_gap=bd,similar_center=cd<=.1,distinct_breadth=bd>=.2))
pd.DataFrame(P).to_csv('outputs/native_three_layer_pairs.csv',index=False)
print(rr.query("threshold==5 and mode=='all' and adjust=='climate_mass'").reindex(columns=['method','food','rows','species','forests','status','beta_DIII','beta_DV','beta_peak','beta_resource','partial_R2_digits','partial_R2_peak','partial_R2_food']).to_string(index=False))
print('\nDIRECT DYADS',s.query("threshold==5 and variable=='food_gap'").to_string(index=False))
print('\n3L',l[l.n>=5].groupby('method').agg(rows=('accepted_key','size'),species=('accepted_key','nunique'),forests=('landscape_id','nunique')).to_string(), pd.DataFrame(P).groupby('method').agg(pairs=('bat1','size'),similar=('similar_center','sum')))

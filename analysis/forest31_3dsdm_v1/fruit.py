"""Genus-held fruit trait-affinity fields and conditional 3-D forest columns.
Scores are relative affinity, not calibrated capture or occupancy probability.
"""
from pathlib import Path
import json
import numpy as np,pandas as pd
from scipy.special import ndtr,expit,logit
from scipy.optimize import minimize
from scipy.stats import spearmanr
P=Path(__file__).parent;I=P/'inputs';O=P/'outputs'
def save(d,n):d.to_csv(O/n,index=False,compression={'method':'gzip','mtime':0} if n.endswith('.gz') else None)
V=pd.read_csv(P.parent/'forest31_macro_bridge_v1/outputs/forest_species_bridge.csv.gz')
V=V[V.guild.eq('fruit')&V.method.eq('capture')].copy()
F=pd.read_csv(P.parent/'forest31_macro_bridge_v1/outputs/forest31_coverage.csv')
RH=pd.read_csv(P.parent/'forest31_macro_bridge_v1/inputs/gedi_profiles.csv');RH=RH[RH.support.eq('5km')&RH.eligible].drop_duplicates('forest').set_index('forest')
T=pd.read_csv(P.parent/'forest31_macro_bridge_v1/outputs/global_functional_species.csv.gz');T['rel_d3']=T.ln_d3-T.ln_mass/3;T['rel_d5']=T.ln_d5-T.ln_mass/3
T=T[T.guild.eq('fruit')].copy()
# Full measured trait set (no acoustic fill from regional contextual estimates).
traitcols=['ln_mass','rel_d3','rel_d5','ln_peak']
targets=T[T.bat_key.isin(V.bat_key)]
U=pd.read_csv(I/'diet_training_units.csv');R=pd.read_csv(I/'fruit_resource_candidates.csv.gz')
C=pd.read_csv(O/'climate_scores31.csv.gz')
# Documented food profiles: equal unit within species, never train with focal genus.
prof=[]
for (mode,b),q in U.groupby(['mode','bat_key']):
 r=dict(mode=mode,bat_key=b,units=len(q),min_distance_km=q.min_distance_km.min())
 for col in ['log_stature','log_width']:
  r[col]=q[col].mean() if col in q else np.nan
  r[col+'_var']=q[col+'_var'].mean() if col+'_var' in q else np.nan
 prof.append(r)
D=pd.DataFrame(prof).merge(T,on='bat_key',validate='many_to_one')
save(D[['mode','bat_key','genus','units','min_distance_km','log_stature','log_width','log_stature_var','log_width_var']+traitcols],'diet_training_species.csv')
fit_rows=[];train_members=[];estimates=[]
arms={'generic':[],'mass':['ln_mass'],'wing':['ln_mass','rel_d3','rel_d5'],'sound':['ln_mass','ln_peak'],'joint':traitcols}
for mode,axes in [('stature',['log_stature']),('dual',['log_stature','log_width'])]:
 for cohort,required,models in [('joint',traitcols,list(arms)),('mass_only',['ln_mass'],['generic','mass'])]:
  d=D[D['mode'].eq(mode)].dropna(subset=axes+required)
  for t in targets.dropna(subset=required).itertuples():
   z=d[d.genus.ne(t.genus)].copy()
   if len(z)<8 or z.genus.nunique()<4:continue
   y=z[axes].to_numpy(float);ym=y.mean(axis=0)
   # Width of documented used-resource trait distributions: pool within-unit variance across independent predator species.
   sigma=np.sqrt(np.maximum(z[[c+'_var' for c in axes]].mean().to_numpy(float),.25))
   assert np.isfinite(sigma).all()
   for b in z.bat_key:train_members.append(dict(mode=mode,cohort=cohort,target=t.bat_key,target_genus=t.genus,train_bat=b,train_genus=z.set_index('bat_key').at[b,'genus']))
   for model in models:
    fs=arms[model]
    if fs:
     x=z[fs].to_numpy(float);mu=x.mean(axis=0);sd=np.maximum(x.std(axis=0),1e-8);x=(x-mu)/sd
     beta=np.linalg.solve(x.T@x+4*np.eye(len(fs)),x.T@(y-ym))
     xx=(np.array([getattr(t,k) for k in fs])-mu)/sd;pred=ym+xx@beta
     for j,ax in enumerate(axes):
      for k,v in zip(fs,beta[:,j]):fit_rows.append(dict(mode=mode,cohort=cohort,bat_key=t.bat_key,model=model,axis=ax,term=k,beta=v))
    else:pred=ym
    # target affinity may be extrapolated; record training range and out-of-range indicators, not clip.
    obs=d[d.bat_key.eq(t.bat_key)]
    r=dict(mode=mode,cohort=cohort,bat_key=t.bat_key,genus=t.genus,model=model,train_species=len(z),train_genera=z.genus.nunique(),stature_mu=pred[0],stature_sigma=sigma[0],stature_obs=obs.log_stature.iloc[0] if len(obs) else np.nan,stature_extrapolated=bool(pred[0]<y[:,0].min() or pred[0]>y[:,0].max()))
    if len(axes)==2:r.update(width_mu=pred[1],width_sigma=sigma[1],width_obs=obs.log_width.iloc[0] if len(obs) else np.nan,width_extrapolated=bool(pred[1]<y[:,1].min() or pred[1]>y[:,1].max()))
    estimates.append(r)
E=pd.DataFrame(estimates);save(E,'held_genus_affinity_estimates.csv');save(pd.DataFrame(train_members).drop_duplicates(),'affinity_training_membership.csv.gz');save(pd.DataFrame(fit_rows),'affinity_ridge_coefficients.csv.gz')
# Food-portfolio test independent of local layer use; same target membership across models.
loss=[]
for (mode,cohort,model),z in E.groupby(['mode','cohort','model']):
 for axis in ['stature','width'] if mode=='dual' else ['stature']:
  q=z.dropna(subset=[axis+'_obs']);loss.append(dict(mode=mode,cohort=cohort,model=model,axis=axis,n=len(q),mse=float(np.mean((q[axis+'_mu']-q[axis+'_obs'])**2)) if len(q) else np.nan))
save(pd.DataFrame(loss),'affinity_diet_loss.csv')
# Fixed Neotropical scope: no extrapolation from Neotropical source fruit dimensions to Old World.
region=F.set_index('forest').region.to_dict();C=C.set_index(['forest','bat_key'])
rows=[];cols=[];support=[];native=[]
bound=np.array([0,5,10,15,20,30,40,np.inf],float)
def cdf(b,h,sig):
 if b<=0:return np.zeros(len(h))
 if np.isinf(b):return np.ones(len(h))
 return ndtr((np.log(b)-np.log(h))/sig)
N=pd.read_csv(P.parents[1]/'database/tables/layer_records.csv.gz')
N=N[N.tier.eq('A')&N.primary_representation.eq(1)&N.method.eq('capture')&N.height_lo_m.notna()&N.height_hi_m.notna()]
native_bounds={}
for forest,q in N.groupby('landscape_id'):
 a=q[['layer','height_lo_m','height_hi_m']].drop_duplicates()
 if len(a)==2 and set(a.layer)=={'lower','upper'}:native_bounds[forest]=a.set_index('layer')[['height_lo_m','height_hi_m']].to_dict('index')
for (forest,panel),a in R.groupby(['forest','resource_panel']):
 rh=float(RH.loc[forest,'rh99']) if forest in RH.index else np.nan
 if not np.isfinite(rh) or rh<=0:continue
 if region[forest] not in ['South America','Mesoamerica']:continue
 for mode,axes in [('stature',['log_stature']),('dual',['log_stature','log_width'])]:
  z=a.dropna(subset=axes).copy();coverage=z.weight.sum()/a.weight.sum()
  eligible=len(z)>=5 and coverage>=.5
  support.append(dict(forest=forest,panel=panel,mode=mode,available_plants=len(a),matched_plants=len(z),coverage=coverage,eligible=eligible,rh99=rh))
  if not eligible:continue
  h=.8*z.h.to_numpy(float);sg=z.sigma.to_numpy(float);w0=z.weight.to_numpy(float)
  # Two representations: metre bins including overflow, and relative-to-canopy bins + above-canopy overflow.
  bb=np.concatenate([np.linspace(0,rh,9),[np.inf]])
  rel=np.stack([cdf(x,h,sg) for x in bb]);abs_=np.stack([cdf(x,h,sg) for x in bound]);rel=np.diff(rel,axis=0);abs_=np.diff(abs_,axis=0)
  for (cohort,bat),q in E[E['mode'].eq(mode)].groupby(['cohort','bat_key']):
   hclim=C.at[(forest,bat),'climate_score']
   if not np.isfinite(hclim):continue
   # For each target and training fold, exactly the same resources for all models.
   for model in ['uniform_resource']+q.model.tolist():
    if model=='uniform_resource':aff=np.ones(len(z))
    else:
     r=q[q.model.eq(model)].iloc[0];lp=-.5*((z.log_stature.to_numpy()-r.stature_mu)/r.stature_sigma)**2
     if mode=='dual':lp-=.5*((z.log_width.to_numpy()-r.width_mu)/r.width_sigma)**2
     aff=np.exp(lp)
    w=w0*aff;tot=w.sum()
    if tot<=1e-12:continue
    relmass=(rel@w)/tot;absmass=(abs_@w)/tot;above=relmass[8];up=relmass[4:].sum()
    assert np.isclose(relmass.sum(),1) and np.isclose(absmass.sum(),1)
    key=dict(forest=forest,bat_key=bat,panel=panel,mode=mode,cohort=cohort,model=model)
    # total relative affinity is not abundance or calibrated across sites; independent plant abundance where known.
    mean_aff=tot/w0.sum()
    rows.append(dict(**key,climate_score=hclim,relative_resource_affinity=mean_aff,potential_upper=up,potential_above_canopy=above,resource_plants=len(z),resource_coverage=coverage,rh99=rh,upper_pavd_share=RH.loc[forest,'p4']+RH.loc[forest,'p5']))
    for typ,edges,mass in [('relative',bb,relmass),('absolute',bound,absmass)]:
     for i,t in enumerate(mass):cols.append(dict(**key,bin_type=typ,bin_id=i,height_lo_m=edges[i],height_hi_m=edges[i+1],conditional_mass=t,climate_score=hclim,relative_resource_affinity=mean_aff,climate_layer_score=hclim*t,climate_food_layer_index=hclim*t*mean_aff))
    if forest in native_bounds:
     m=[]
     for layer in ['lower','upper']:
      a0=native_bounds[forest][layer];m.append(float(w@(cdf(a0['height_hi_m'],h,sg)-cdf(a0['height_lo_m'],h,sg))/tot))
     if sum(m)>1e-10:native.append(dict(**key,lower_mass=m[0],upper_mass=m[1],native_predicted_upper=m[1]/sum(m),native_bounds=str(native_bounds[forest])))
A=pd.DataFrame(rows);B=pd.DataFrame(cols);S=pd.DataFrame(support);N1=pd.DataFrame(native)
save(A,'fruit_surface_summary.csv.gz');save(B,'fruit_3d_surfaces.csv.gz');save(S,'fruit_resource_support.csv');save(N1,'fruit_native_intervals.csv.gz')
# Strict comparable observed rows; region & horizontal climate fit present, same resource taxa in each model.
obs=V[['forest','bat_key','upper_share','n','genus','ln_mass','ln_d3','ln_d5','ln_peak','rh99','upper_pavd_share']].copy()
obs['rel_d3']=obs.ln_d3-obs.ln_mass/3;obs['rel_d5']=obs.ln_d5-obs.ln_mass/3
def eval_group(a,mode,panel,cohort):
 a=a[a['mode'].eq(mode)&a.panel.eq(panel)&a.cohort.eq(cohort)]
 wide=a.pivot(index=['forest','bat_key'],columns='model',values='potential_upper').reset_index()
 req=['uniform_resource','generic','mass']+(['wing','sound','joint'] if cohort=='joint' else [])
 if not set(req)<=set(wide):return None
 z=wide.merge(obs,on=['forest','bat_key'],validate='one_to_one').merge(a[a.model.eq('generic')][['forest','bat_key','climate_score','resource_coverage']],on=['forest','bat_key'],validate='one_to_one').dropna(subset=req+['rh99','upper_pavd_share'])
 return z
def contrast(z,x,group):
 q=z[z.groupby(group).forest.transform('size')>=2].copy()
 if group=='bat_key':q=q[q.groupby(group).forest.transform('nunique')>=2]
 else:q=q[q.groupby(group).bat_key.transform('nunique')>=2]
 if len(q)<4:return np.nan,len(q),0
 p=q[x]-q.groupby(group)[x].transform('mean');y=q.upper_share-q.groupby(group).upper_share.transform('mean');w=1/q.groupby(group).forest.transform('size')
 denom=float(np.sum(w*p*p))
 return (float(np.sum(w*p*y)/denom) if denom>1e-10 else np.nan,len(q),q[group].nunique())
evals=[];mem=[];cal=[];pair=[]
def fit_frac(train,test,features):
 ww=1/train.groupby('forest').forest.transform('size').to_numpy(float);ww=ww/ww.mean()
 Y=train.upper_share.to_numpy(float)
 xt=train[features].to_numpy(float);xe=test[features].to_numpy(float)
 mu=xt.mean(axis=0);sd=np.maximum(xt.std(axis=0),1e-7)
 X=np.column_stack([np.ones(len(train)),(xt-mu)/sd]);Z=np.column_stack([np.ones(len(test)),(xe-mu)/sd])
 def fn(b):
  eta=X@b;v=float(np.sum(ww*(np.logaddexp(0,eta)-Y*eta))+.5*4*np.dot(b[1:],b[1:]));g=X.T@(ww*(expit(eta)-Y));g[1:]+=4*b[1:];return v,g
 r=minimize(fn,np.zeros(X.shape[1]),jac=True,method='L-BFGS-B')
 if not r.success:return np.full(len(test),np.nan)
 return expit(Z@r.x)
for (mode,panel,cohort),_ in A.groupby(['mode','panel','cohort']):
 z=eval_group(A,mode,panel,cohort)
 if z is None or len(z)<4:continue
 z=z.copy();z['uniform_space']=.5
 arms1=['uniform_space','uniform_resource','generic','mass']+(['wing','sound','joint'] if cohort=='joint' else [])
 scope=dict(mode=mode,panel=panel,cohort=cohort)
 for _,r in z.iterrows():mem.append(dict(**scope,**r.to_dict()))
 for model in arms1:
  for group in ['forest','bat_key']:
   beta,n,ng=contrast(z,model,group)
   loo=[contrast(z[z.forest.ne(f)],model,group)[0] for f in z.forest.unique()];loo=[v for v in loo if np.isfinite(v)]
   evals.append(dict(**scope,model=model,contrast=group,rows=len(z),forests=z.forest.nunique(),species=z.bat_key.nunique(),contrast_rows=n,contrast_groups=ng,beta=beta,loo_min=min(loo,default=np.nan),loo_max=max(loo,default=np.nan),raw_mse=float(np.mean((z[model]-z.upper_share)**2))))
 # Same-climate observed pair: H scores difference <=0.1, same forest, not independent dyads.
 for f,q in z.groupby('forest'):
  for j in range(len(q)):
   for k in range(j+1,len(q)):
    x,y=q.iloc[j],q.iloc[k]
    if abs(x.climate_score-y.climate_score)>.1:continue
    pair.append(dict(**scope,forest=f,bat_a=x.bat_key,bat_b=y.bat_key,climate_gap=abs(x.climate_score-y.climate_score),observed_gap=y.upper_share-x.upper_share,**{model:y[model]-x[model] for model in arms1}))
 # Calibrate vertical allocation, conditional on climate, traits and forest structure; all arms same held forest membership.
 features=['climate_score','rh99','upper_pavd_share','ln_mass']+(['rel_d3','rel_d5','ln_peak'] if cohort=='joint' else [])
 for held in z.forest.unique():
  tr=z[z.forest.ne(held)];te=z[z.forest.eq(held)]
  if tr.forest.nunique()<4 or len(tr)<12:continue
  for model in ['base']+arms1[1:]:
   ft=features if model=='base' else features+[model]
   p=fit_frac(tr,te,ft)
   for (_,r),pp in zip(te.iterrows(),p):cal.append(dict(**scope,model=model,forest=held,bat_key=r.bat_key,observed_upper=r.upper_share,predicted_upper=pp))
M=pd.DataFrame(mem);Ev=pd.DataFrame(evals);Cal=pd.DataFrame(cal);Pa=pd.DataFrame(pair)
save(M,'matched_bat_membership.csv.gz');save(Ev,'raw_ecological_contrasts.csv');save(Cal,'held_forest_vertical_calibration.csv.gz');save(Pa,'similar_climate_pairs.csv.gz')
# Forest-equal LOFO calibration summaries (fractional Bernoulli cross entropy).
cs=[]
for (mode,panel,cohort,model),z in Cal.groupby(['mode','panel','cohort','model']):
 z=z.dropna(subset=['predicted_upper']);p=z.predicted_upper.clip(1e-8,1-1e-8);z=z.assign(loss=-(z.observed_upper*np.log(p)+(1-z.observed_upper)*np.log1p(-p)),sq=(z.predicted_upper-z.observed_upper)**2)
 cs.append(dict(mode=mode,panel=panel,cohort=cohort,model=model,rows=len(z),forests=z.forest.nunique(),species=z.bat_key.nunique(),forest_equal_logloss=z.groupby('forest').loss.mean().mean(),forest_equal_mse=z.groupby('forest').sq.mean().mean()))
save(pd.DataFrame(cs),'calibration_scores.csv')
# Held-forest calibrated 3D layer columns for exactly scored observed targets.
Cal=Cal[Cal.model.ne('base')].dropna(subset=['predicted_upper'])
relative=B[B.bin_type.eq('relative')].merge(Cal,on=['forest','bat_key','panel','mode','cohort','model'],validate='many_to_one')
if len(relative):
 relative['upper_bin']=relative.bin_id.ge(4)
 relative['raw_group_mass']=relative.groupby(['forest','bat_key','panel','mode','cohort','model','upper_bin']).conditional_mass.transform('sum')
 desired=np.where(relative.upper_bin,relative.predicted_upper,1-relative.predicted_upper)
 relative['calibrated_layer_mass']=relative.conditional_mass/relative.raw_group_mass*desired
 relative['calibrated_climate_layer_score']=relative.climate_score*relative.calibrated_layer_mass
 save(relative,'calibrated_3d_observed_columns.csv.gz')
print('RAW matched');print(Ev.query("panel=='presence_union_15km' and contrast=='forest'")[['mode','cohort','model','rows','forests','species','beta','loo_min','loo_max','raw_mse']].to_string(index=False))
print('CAL');print(pd.DataFrame(cs).query("panel=='presence_union_15km'").to_string(index=False))
print('climate-resource raw projection',A[['forest','bat_key']].drop_duplicates().shape,'n forests',A.forest.nunique(), 'projected bats',A.bat_key.nunique(), 'layer rows',len(B))

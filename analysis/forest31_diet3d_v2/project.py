"""Known external food niches projected on the 31-forest registered frame.
Primary one-axis species membership frozen by #191's support, independent of raw sign.
No local capture in constructing raw resource weights; calibration is a separate output.
"""
from pathlib import Path
import numpy as np,pandas as pd,json
from scipy.special import ndtr,expit
from scipy.optimize import minimize
P=Path(__file__).resolve().parent;O=P/'outputs';O.mkdir(exist_ok=True);Q=P.parent/'forest31_3dsdm_v1';I=Q/'inputs';A=Q/'outputs';B=P.parent/'forest31_macro_bridge_v1'
def save(d,name):d.to_csv(O/name,index=False,compression={'method':'gzip','mtime':0} if name.endswith('.gz') else None)
def read(n):return pd.read_csv(A/n)
E=read('held_genus_affinity_estimates.csv');D=read('diet_training_species.csv');M=read('oracle_external_diet_membership.csv.gz');R=pd.read_csv(I/'fruit_resource_candidates.csv.gz');C=read('climate_scores31.csv.gz').set_index(['forest','bat_key'])
F=pd.read_csv(B/'outputs/forest31_coverage.csv');V=pd.read_csv(B/'outputs/forest_species_bridge.csv.gz');V=V[V.guild.eq('fruit')&V.method.eq('capture')].copy()
S=read('fruit_resource_support.csv');R=R.rename(columns={'resource_panel':'panel'})
N=pd.read_csv(P.parents[1]/'database/tables/layer_records.csv.gz')
N=N[N.tier.eq('A')&N.primary_representation.eq(1)&N.method.eq('capture')&N.height_lo_m.notna()&N.height_hi_m.notna()]
native={}
for f,q in N.groupby('landscape_id'):
 k=q[['layer','height_lo_m','height_hi_m']].drop_duplicates()
 if len(k)==2 and set(k.layer)=={'lower','upper'}:native[f]=k.set_index('layer')[['height_lo_m','height_hi_m']].to_dict('index')
modes=[('stature','mass_only','stature19'),('dual','joint','dual9')]
panels=['presence_union_15km','presence_union_5km','named_counts']
absedges=np.array([0,5,10,15,20,30,40,np.inf])
def cdf(z,h,sig):
 if z<=0:return np.zeros(len(h))
 if np.isinf(z):return np.ones(len(h))
 return ndtr((np.log(z)-np.log(h))/sig)
columns=[];summ=[];coverage=[];profiles=[];natives=[]
for mode,cohort,scope in modes:
 primary=M[(M['mode']==mode)&(M.cohort==cohort)&(M.panel==panels[0])].copy()
 keys=sorted(primary.bat_key.unique())
 assert len(keys)==(19 if scope=='stature19' else 9)
 ee=E[(E['mode']==mode)&(E.cohort==cohort)&(E.model=='generic')].set_index('bat_key').loc[keys]
 axes=['log_stature']+(['log_width'] if mode=='dual' else [])
 # One shared width, no fold/genus-specific scale or trait term. Derived from the same documented external species portfolios.
 pool=D[(D['mode']==mode)&D.bat_key.isin(keys)]
 assert set(pool.bat_key)==set(keys)
 shared=np.sqrt(np.maximum(pool[[a+'_var' for a in axes]].mean().to_numpy(float),.25))
 for bat,e in ee.iterrows():
  d=pool[pool.bat_key.eq(bat)].iloc[0]
  profiles.append(dict(scope=scope,bat_key=bat,genus=e.genus,external_diet_units=d.units,nearest_focal_km=d.min_distance_km,log_stature=e.stature_obs,stature_sigma=e.stature_sigma,shared_stature_sigma=shared[0],log_width=e.width_obs if mode=='dual' else np.nan,width_sigma=e.width_sigma if mode=='dual' else np.nan,shared_width_sigma=shared[1] if mode=='dual' else np.nan))
 for f in F.forest:
  for panel in panels:
   ss=S[(S.forest==f)&(S.panel==panel)&(S['mode']==mode)]
   rf=R[(R.forest==f)&(R.panel==panel)]
   eligible=len(ss)==1 and bool(ss.eligible.iloc[0])
   for bat in keys:
    hcl=C.at[(f,bat),'climate_score'];e=ee.loc[bat]
    present=((V.forest==f)&(V.bat_key==bat)).any()
    matched=((primary.forest==f)&(primary.bat_key==bat)).any() if panel==panels[0] else ((M.forest==f)&(M.bat_key==bat)&(M.panel==panel)&(M['mode']==mode)&(M.cohort==cohort)).any()
    reason='eligible' if eligible and np.isfinite(hcl) else ('missing climate and supported resources' if not eligible and not np.isfinite(hcl) else 'missing supported resources' if not eligible else 'missing climate')
    coverage.append(dict(scope=scope,forest=f,panel=panel,bat_key=bat,climate_score=hcl,resource_eligible=eligible,projection_status=reason,observed_capture=present,parent_matched_observed=matched))
    if reason!='eligible':continue
    z=rf.dropna(subset=axes);rh=float(ss.rh99.iloc[0]);cov=float(ss.coverage.iloc[0]);assert len(z)==ss.matched_plants.iloc[0]
    h=.8*z.h.to_numpy(float);sg=z.sigma.to_numpy(float);w0=z.weight.to_numpy(float);rledge=np.r_[np.linspace(0,rh,9),np.inf]
    rel=np.diff(np.stack([cdf(x,h,sg) for x in rledge]),axis=0);ab=np.diff(np.stack([cdf(x,h,sg) for x in absedges]),axis=0)
    observed_mu=np.array([e.stature_obs]+([e.width_obs] if mode=='dual' else []));fold_std=np.array([e.stature_sigma]+([e.width_sigma] if mode=='dual' else []))
    x=z[axes].to_numpy(float)
    for model,sigma in [('uniform_resource',None),('external_diet',fold_std),('external_diet_common_width',shared)]:
     aff=np.ones(len(z)) if model=='uniform_resource' else np.exp(-.5*np.sum(((x-observed_mu)/sigma)**2,axis=1))
     w=w0*aff;tot=w.sum();assert tot>1e-12
     rm=rel@w/tot;am=ab@w/tot;mean_aff=tot/w0.sum()
     k=dict(scope=scope,forest=f,bat_key=bat,panel=panel,model=model)
     summ.append(dict(**k,climate_score=hcl,resource_affinity=mean_aff,potential_upper=rm[4:].sum(),above_canopy=rm[-1],resource_plants=len(z),resource_coverage=cov,rh99=rh,observed_capture=present,parent_matched_observed=matched))
     for typ,edges,ma in [('absolute',absedges,am),('relative',rledge,rm)]:
      for j,m in enumerate(ma):
       columns.append(dict(**k,bin_type=typ,bin_id=j,height_lo_m=edges[j],height_hi_m=edges[j+1],conditional_mass=m,climate_score=hcl,resource_affinity=mean_aff,climate_layer_score=hcl*m,climate_food_layer_index=hcl*m*mean_aff))
     if f in native:
      ma=[w@(cdf(native[f][l]['height_hi_m'],h,sg)-cdf(native[f][l]['height_lo_m'],h,sg))/tot for l in ['lower','upper']]
      if sum(ma)>1e-10:natives.append(dict(**k,lower_mass=ma[0],upper_mass=ma[1],native_upper=ma[1]/sum(ma),lower_lo=native[f]['lower']['height_lo_m'],lower_hi=native[f]['lower']['height_hi_m'],upper_lo=native[f]['upper']['height_lo_m'],upper_hi=native[f]['upper']['height_hi_m']))
COV=pd.DataFrame(coverage);A1=pd.DataFrame(summ);L=pd.DataFrame(columns);N1=pd.DataFrame(natives)
save(COV,'registered_target_support.csv.gz');save(pd.DataFrame(profiles),'external_food_profiles.csv');save(A1,'column_summary.csv.gz');save(L,'diet_3d_columns.csv.gz');save(N1,'native_interval_columns.csv.gz')
# Equal forest/species centered slopes, raw comparisons on exactly parent matched membership.
def contrast(q,feat,group):
 q=q[q.groupby(group).forest.transform('size')>=2]
 if len(q)<4:return np.nan,0,0
 x=q[feat]-q.groupby(group)[feat].transform('mean');y=q.upper_share-q.groupby(group).upper_share.transform('mean');w=1/q.groupby(group).forest.transform('size');den=float(np.sum(w*x*x))
 return float(np.sum(w*x*y)/den) if den>1e-10 else np.nan,len(q),q[group].nunique()
obs=[];effects=[];influence=[];pairs=[];fits=[];matches=[];intvs=[]
def frac(train,test,features):
 w=1/train.groupby('forest').forest.transform('size').to_numpy(float);w=w/w.mean();y=train.upper_share.to_numpy(float)
 x=train[features].to_numpy(float);t=test[features].to_numpy(float);mu=x.mean(0);sd=np.maximum(x.std(0),1e-7)
 x=np.c_[np.ones(len(x)),(x-mu)/sd];t=np.c_[np.ones(len(t)),(t-mu)/sd]
 def fn(b):
  eta=x@b;loss=np.sum(w*(np.logaddexp(0,eta)-y*eta))+2*np.dot(b[1:],b[1:]);gr=x.T@(w*(expit(eta)-y));gr[1:]+=4*b[1:];return loss,gr
 r=minimize(fn,np.zeros(x.shape[1]),jac=True,method='L-BFGS-B');assert r.success
 return expit(t@r.x)
for mode,cohort,scope in modes:
 for panel in panels:
  m=M[(M['mode']==mode)&(M.cohort==cohort)&(M.panel==panel)].copy()
  if m.empty:continue
  x=A1[(A1.scope==scope)&(A1.panel==panel)].pivot(index=['forest','bat_key'],columns='model',values='potential_upper').reset_index()
  q=m.merge(x,on=['forest','bat_key'],validate='one_to_one',suffixes=('_parent',''))
  # primary cohort unchanged, each secondary uses its own exact parent rows restricted to frozen taxa.
  assert len(q)==len(m[m.bat_key.isin(pd.DataFrame(profiles).query("scope==@scope").bat_key)])
  assert np.allclose(q.external_diet,q.oracle_external_diet) and np.allclose(q.uniform_resource,q.uniform_resource_parent)
  q['scope']=scope;q['uniform_space']=.5
  obs.append(q)
  for mod in ['uniform_space','uniform_resource','external_diet','external_diet_common_width']:
   for g in ['forest','bat_key']:
    beta,n,ng=contrast(q,mod,g);effects.append(dict(scope=scope,panel=panel,model=mod,contrast=g,rows=len(q),forests=q.forest.nunique(),species=q.bat_key.nunique(),contrast_rows=n,groups=ng,beta=beta,mse=float(np.mean((q[mod]-q.upper_share)**2))))
    if mod.startswith('external_diet'):
     for ex in ['forest','bat_key','genus']:
      for k in q[ex].unique():
       be,nn,nng=contrast(q[q[ex].ne(k)],mod,g);influence.append(dict(scope=scope,panel=panel,model=mod,contrast=g,excluded_type=ex,excluded=k,beta=be,rows=nn,groups=nng))
  for f,z in q.groupby('forest'):
   for j in range(len(z)):
    for k in range(j+1,len(z)):
     a,b=z.iloc[j],z.iloc[k];gap=abs(a.climate_score-b.climate_score)
     if gap>.1:continue
     pairs.append(dict(scope=scope,panel=panel,forest=f,bat_a=a.bat_key,bat_b=b.bat_key,climate_gap=gap,observed_gap=b.upper_share-a.upper_share,diet_gap=b.external_diet-a.external_diet,common_width_gap=b.external_diet_common_width-a.external_diet_common_width))
  base=['climate_score','rh99','upper_pavd_share','ln_mass']+(['rel_d3','rel_d5','ln_peak'] if scope=='dual9' else [])
  arms={'base':base,'resource':base+['uniform_resource'],'diet':base+['external_diet'],'resource_diet':base+['uniform_resource','external_diet'],'resource_diet_common_width':base+['uniform_resource','external_diet_common_width']}
  for f in q.forest.unique():
   tr=q[q.forest.ne(f)];te=q[q.forest.eq(f)]
   if tr.forest.nunique()<4 or len(tr)<12:continue
   for mod,fts in arms.items():
    pp=frac(tr,te,fts)
    for (_,a),p in zip(te.iterrows(),pp):fits.append(dict(scope=scope,panel=panel,forest=f,bat_key=a.bat_key,model=mod,pred_upper=p,obs_upper=a.upper_share))
  v=N1[(N1.scope==scope)&(N1.panel==panel)].merge(q[['forest','bat_key','upper_share']],on=['forest','bat_key'],validate='many_to_one')
  if len(v):
   for mod,z in v.groupby('model'):
    beta,n,ng=contrast(z,'native_upper','forest');intvs.append(dict(scope=scope,panel=panel,model=mod,rows=len(z),forests=z.forest.nunique(),species=z.bat_key.nunique(),beta=beta,contrast_rows=n,contrast_forests=ng,mse=np.mean((z.native_upper-z.upper_share)**2)))
OBS=pd.concat(obs,ignore_index=True);EFF=pd.DataFrame(effects);FITS=pd.DataFrame(fits)
save(OBS,'matched_capture_rows.csv.gz');save(EFF,'ecological_effects.csv');save(pd.DataFrame(influence),'delete_group_influence.csv.gz');save(pd.DataFrame(pairs),'similar_climate_pairs.csv.gz');save(FITS,'held_forest_predictions.csv.gz');save(pd.DataFrame(intvs),'native_interval_evaluation.csv')
for scope,z in OBS.groupby('scope'):
 a=z[z.panel.eq(panels[0])]
 for panel in panels[1:]:
  b=z[z.panel.eq(panel)];q=a.merge(b,on=['forest','bat_key'],suffixes=('_15','_alt'),validate='one_to_one')
  if not len(q):continue
  q['upper_share']=q.upper_share_15
  for mod in ['uniform_resource','external_diet','external_diet_common_width']:
   for s,p in [('_15',panels[0]),('_alt',panel)]:
    for g in ['forest','bat_key']:
     be,n,ng=contrast(q,mod+s,g);matches.append(dict(scope=scope,alt_panel=panel,panel=p,model=mod,contrast=g,rows=len(q),forests=q.forest.nunique(),species=q.bat_key.nunique(),beta=be,contrast_rows=n,groups=ng))
save(pd.DataFrame(matches),'common_scale_effects.csv')
p=FITS.pred_upper.clip(1e-8,1-1e-8);FITS['loss']=-(FITS.obs_upper*np.log(p)+(1-FITS.obs_upper)*np.log1p(-p))
scores=FITS.groupby(['scope','panel','model','forest']).loss.mean().reset_index().groupby(['scope','panel','model']).agg(logloss=('loss','mean'),forests=('forest','nunique')).reset_index()
save(scores,'held_forest_scores.csv')
# Conditional calibrated mass, not new evidence for exact heights. Relative shape adjusted by held-forest resource+diet model.
ca=FITS[FITS.model.eq('resource_diet')].drop(columns='model')
cal=L[L.bin_type.eq('relative')&L.model.eq('external_diet')].merge(ca,on=['scope','panel','forest','bat_key'],validate='many_to_one')
g=['scope','panel','forest','bat_key','model'];cal['upper_bin']=cal.bin_id.ge(4);den=cal.groupby(g+['upper_bin']).conditional_mass.transform('sum')
cal['calibrated_mass']=cal.conditional_mass/den*np.where(cal.upper_bin,cal.pred_upper,1-cal.pred_upper);cal['calibrated_climate_layer_score']=cal.climate_score*cal.calibrated_mass
save(cal,'held_forest_calibrated_columns.csv.gz')
# Explicitly 31 forest rows, primary columns separate from observations.
fc=[]
for f in F.forest:
 c=COV[(COV.forest==f)&COV.scope.eq('stature19')&COV.panel.eq(panels[0])]
 fc.append(dict(forest=f,target_species=len(c),climate_species=c.climate_score.notna().sum(),resource_eligible=c.resource_eligible.any(),projected_species=c.projection_status.eq('eligible').sum(),matched_observed_species=c.parent_matched_observed.sum()))
save(pd.DataFrame(fc),'forest31_coverage.csv')
key=['scope','panel','forest','bat_key','model','bin_type']
agg=L.groupby(key).agg(m=('conditional_mass','sum'),score=('climate_score','first'),s=('climate_layer_score','sum'),aff=('resource_affinity','first'),food=('climate_food_layer_index','sum'))
assert np.allclose(agg.m,1,atol=1e-12) and np.allclose(agg.score,agg.s,atol=1e-12) and np.allclose(agg.food,agg.score*agg.aff,atol=1e-12)
assert np.allclose(cal.groupby(g).calibrated_mass.sum(),1,atol=1e-12)
assert np.isfinite(cal.calibrated_mass).all()
primary=A1.query("scope=='stature19' and panel=='presence_union_15km' and model=='external_diet'")
print('primary projection',len(primary),'forests',primary.forest.nunique(),'species',primary.bat_key.nunique(),'capture associated',primary.parent_matched_observed.sum())
print('full layers',len(L),'maxerr',np.max(abs(agg.m-1)))
print(EFF.query("scope=='stature19' and panel=='presence_union_15km'").to_string(index=False))
print(scores.query("scope=='stature19'").to_string(index=False))

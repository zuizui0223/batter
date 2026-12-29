"""Independent acoustic and flight-mechanical opportunity scenarios on the fixed forest31 frame.
No calibrated probability of finding or capturing prey; no capture response used to build stages.
"""
from pathlib import Path
import numpy as np,pandas as pd,json
from scipy.special import ndtr
from scipy.stats import spearmanr, wilcoxon
P=Path(__file__).resolve().parent;I=P/'inputs';O=P/'outputs';B=P.parent;Q=B/'forest31_3dsdm_v1';V=B/'forest31_diet3d_v2';M=B/'forest31_macro_bridge_v1'
def save(d,n):d.to_csv(O/n,index=False,compression={'method':'gzip','mtime':0} if n.endswith('.gz') else None)
def norm(x):return x/x.sum()
def cdf(z,h,s):
 return np.zeros_like(h) if z<=0 else ndtr((np.log(z)-np.log(h))/s)
def alpha(f,temp=25,rh=70):
 f=np.asarray(f)*1e3;T=temp+273.15;T0=293.15
 h=rh*10**(-6.8346*(273.16/T)**1.261+4.6151)
 o=24+4.04e4*h*(.02+h)/(.391+h)
 n=(T/T0)**(-.5)*(9+280*h*np.exp(-4.17*((T/T0)**(-1/3)-1)))
 return 8.686*f*f*(1.84e-11*(T/T0)**.5+(T/T0)**(-2.5)*(.01275*np.exp(-2239.1/T)/(o+f*f/o)+.1068*np.exp(-3352/T)/(n+f*f/n)))
def range_m(f,ts,sl,threshold):
 # Source at 0.1m, target strength referenced to 1m; two-way spherical spreading =20+40log10(r).
 lo=np.full(np.shape(ts),.001);hi=np.full(np.shape(ts),100.)
 for _ in range(45):
  r=(lo+hi)/2;sig=sl+ts-20-40*np.log10(r)-2*alpha(f)*r
  lo=np.where(sig>=threshold,r,lo);hi=np.where(sig>=threshold,hi,r)
 return (lo+hi)/2
abr=pd.read_csv(I/'abr_individual_frequency.csv').replace({'gardnerycteris_crenulatum':'gardnerycteris_crenulata','lophostoma_silvicolum':'lophostoma_silvicola'})
calls=pd.read_csv(I/'measured_calls.csv').replace({'gardnerycteris_crenulatum':'gardnerycteris_crenulata','lophostoma_silvicolum':'lophostoma_silvicola'})
flight=pd.read_csv(I/'flight_acceleration_species.csv')
trials=pd.read_csv(I/'moth_capture_trials.csv')
G=pd.read_csv(M/'outputs/global_functional_species.csv.gz')
T=pd.read_csv(P.parents[1]/'database/tables/traits.csv.gz')
F=pd.read_csv(V/'outputs/forest31_coverage.csv');obs=pd.read_csv(V/'outputs/matched_capture_rows.csv.gz').query("scope=='stature19' and panel=='presence_union_15km'")
S=pd.read_csv(V/'outputs/external_food_profiles.csv').query("scope=='stature19'").set_index('bat_key')
br=pd.read_csv(M/'outputs/forest_species_bridge.csv.gz')
g=G[['bat_key','genus','guild','laryngeal_group','peak_updated','peak_evidence','ln_mass','digit3_mm','digit5_mm']].merge(T[['accepted_key','mass_g','aspect_ratio','wing_loading_N_m2']],left_on='bat_key',right_on='accepted_key',how='left',validate='one_to_one').drop(columns='accepted_key')
g=g.merge(calls[['bat_key','peak_khz']],how='left',on='bat_key',validate='one_to_one').merge(flight[['bat_key','mass_g','ar','derived_wl','ifa']].rename(columns={'mass_g':'flight_mass'}),how='left',on='bat_key',validate='one_to_one')
g['peak']=g.peak_updated.fillna(g.peak_khz)
g['peak_source']=np.where(g.peak_updated.notna(),g.peak_evidence,np.where(g.peak_khz.notna(),'Geipel measured calls','missing'))
for k,q in [('mass_g','flight_mass'),('aspect_ratio','ar'),('wing_loading_N_m2','derived_wl')]:
 g[k+'_source']=np.where(g[k].notna(),'canonical',np.where(g[q].notna(),'Miranda measured / derived from mean mass, span and AR','missing'))
 g[k]=g[k].fillna(g[q])
g['mass_g']=g.mass_g.fillna(np.exp(g.ln_mass)) # log mass in grams; separately labelled
g.loc[g.mass_g_source.eq('missing')&g.mass_g.notna(),'mass_g_source']='parent global ln_mass'
g['span_m']=np.sqrt(g.aspect_ratio*g.mass_g*.001*9.81/g.wing_loading_N_m2)
g['turn_radius_m']=2*g.wing_loading_N_m2/(1.2*1.5*9.81) # bank 45 degrees
g['clearance_m']=g.span_m+2*g.turn_radius_m
am=abr.groupby(['bat_key','freq_khz']).abr_threshold_db.mean().reset_index()
def threshold(b,f):
 a=am[am.bat_key.eq(b)].sort_values('freq_khz').dropna(subset=['abr_threshold_db'])
 if len(a)<2 or not np.isfinite(f) or f<a.freq_khz.min() or f>a.freq_khz.max():return np.nan
 return np.interp(f,a.freq_khz,a.abr_threshold_db)
g['abr_at_peak_db']= [threshold(b,f) for b,f in zip(g.bat_key,g.peak)]
g['acoustic_available']=g.laryngeal_group&g.peak.gt(0)
g['wing_available']=g.clearance_m.gt(0)
g['both_available']=g.acoustic_available&g.wing_available
g['forest31_observed']=g.bat_key.isin(br.bat_key);g['fruit19']=g.bat_key.isin(S.index)
g['doi_abr']=np.where(g.abr_at_peak_db.notna(),'10.5281/zenodo.4672839','')
save(g,'global_stage_traits.csv.gz');g=g.set_index('bat_key')
coverage=[]
for name,d in [('global',g),('forest31_taxa',g[g.forest31_observed]),('fruit19',g[g.fruit19])]:
 coverage.append(dict(frame=name,taxa=len(d),peak=d.acoustic_available.sum(),wing=d.wing_available.sum(),both=d.both_available.sum(),measured_abr_at_peak=d.abr_at_peak_db.notna().sum(),measured_ifa=d.ifa.notna().sum(),new_calls=d.peak_source.eq('Geipel measured calls').sum(),new_derived_wl=d.wing_loading_N_m2_source.str.startswith('Miranda').sum()))
save(pd.DataFrame(coverage),'trait_coverage.csv')
# Observed ABR vs own measured call frequency: not behavioral sensing; compare canonical interspecific variation.
ar=[]
for a in calls.itertuples():
 t=threshold(a.bat_key,a.peak_khz)
 if np.isfinite(t):
  z=am[am.bat_key.eq(a.bat_key)];ar.append(dict(bat_key=a.bat_key,peak_khz=a.peak_khz,abr_at_measured_peak_db=t,n_ind=abr[abr.bat_key.eq(a.bat_key)].individual_id.nunique(),best_measured_threshold_db=z.abr_threshold_db.min()))
save(pd.DataFrame(ar),'hearing_benchmark.csv')
# Wing association independent from acoustic data. Identical species means, leave genus out. 
def ridge(tr,te,features):
 x=np.log(tr[features].to_numpy());t=np.log(te[features].to_numpy());u=x.mean(0);s=np.maximum(x.std(0),1e-9)
 x=np.c_[np.ones(len(x)),(x-u)/s];t=np.c_[np.ones(len(t)),(t-u)/s]
 return np.exp(t@np.linalg.solve(x.T@x+np.diag([0]+[1]*len(features)),x.T@np.log(tr.ifa)))
flight['genus']=flight.bat_key.str.split('_').str[0]
wp=[]
for gn,te in flight.groupby('genus'):
 tr=flight[flight.genus.ne(gn)]
 for mod,fe in [('mass',['mass_g']),('mass_AR',['mass_g','ar']),('mass_AR_WL',['mass_g','ar','derived_wl'])]:
  for (i,r),pred in zip(te.iterrows(),ridge(tr,te,fe)):wp.append(dict(bat_key=r.bat_key,genus=gn,n_flight=r.n_flight,model=mod,ifa=r.ifa,pred=pred))
wp=pd.DataFrame(wp);save(wp,'flight_benchmark_hold_genus.csv');save(wp.assign(ae=abs(wp.pred-wp.ifa)).groupby('model').agg(n=('ifa','size'),mae=('ae','mean')).reset_index(),'flight_benchmark_scores.csv')
ma=trials.groupby(['treatment','bat_id']).capture.agg(['size','mean']).reset_index();save(ma,'moth_capture_by_bat.csv')
m=ma.pivot(index='bat_id',columns='treatment',values='mean').dropna(subset=['Bat-Intact A. luna','Bat-Ablated A. luna']);dif=m['Bat-Ablated A. luna']-m['Bat-Intact A. luna']
mt=trials.groupby('treatment').capture.agg(['size','sum','mean']).reset_index();save(mt,'moth_capture_summary.csv')
(Path(O/'moth_paired.json')).write_text(json.dumps(dict(n_bats=len(dif),mean_paired_difference=float(dif.mean()),wilcoxon_p=float(wilcoxon(dif).pvalue)),indent=2))
# Fixed forest frame. Stage support is explicitly limited to GEDI's measured 0–30m profile.
E=pd.read_csv(M/'inputs/gedi_profiles.csv').query("support=='5km' and eligible").set_index('forest')
R=pd.read_csv(Q/'inputs/fruit_resource_candidates.csv.gz').query("resource_panel=='presence_union_15km'")
base=pd.read_csv(V/'outputs/diet_3d_primary_19species.csv.gz').query("model=='external_diet' and bin_type=='relative'")
base=base.groupby(['forest','bat_key']).agg(climate_score=('climate_score','first'),resource_affinity=('resource_affinity','first'),rh99=('height_lo_m','max')).reset_index()
scenarios=[('central',95,20,.5,1),('weak_sound',90,40,.5,1),('strong_sound',105,10,.5,1),('high_threshold_context',95,70,.5,1),('acoustic_only',95,20,1,1),('no_acoustic',95,20,0,1),('weak_wing',95,20,.5,.5),('strong_wing',95,20,.5,2)]
rows=[];summ=[];reg=[]
for f in F.forest:
 for b,s in S.iterrows():
  a=base[(base.forest==f)&(base.bat_key==b)]
  t=g.loc[b]
  reason='supported' if len(a) and f in E.index and t.both_available else 'missing stage traits' if not t.both_available else 'missing parent climate/resource column' if a.empty else 'missing GEDI'
  reg.append(dict(forest=f,bat_key=b,reason=reason,acoustic_available=t.acoustic_available,wing_available=t.wing_available,observed=bool(((obs.forest==f)&(obs.bat_key==b)).any())))
  if reason!='supported':continue
  z=R[R.forest.eq(f)].dropna(subset=['log_stature','h','sigma','weight']);assert len(z)>0
  h=.8*z.h.to_numpy();sig=z.sigma.to_numpy();w=z.weight.to_numpy()*np.exp(-.5*((z.log_stature-s.log_stature)/s.stature_sigma)**2)
  w=w.to_numpy();width=z.fruit_width_mm.to_numpy();known=np.isfinite(width)&(width>0)
  wc=w[known].sum()/w.sum();width=np.where(known,width,20.)
  ts=np.clip(-20+40*np.log10(width/20),-50,5) # explicit target-strength scenario, not fruit acoustics measurement.
  rh=float(a.rh99.iloc[0]);cut=rh/2
  edges=np.sort(np.unique(np.r_[np.arange(0,31,5),cut]));edges=edges[edges<=30]
  Dm=np.diff(np.stack([cdf(v,h,sig) for v in edges]),axis=0)
  tot=(Dm@w).sum();support_mass=tot/w.sum();assert tot>0
  pa=E.loc[f,['p'+str(j) for j in range(6)]].to_numpy(float)
  pavd=pa[np.minimum(5,np.floor((edges[:-1]+edges[1:])/10).astype(int))]
  climate=float(a.climate_score.iloc[0]);aff=float(a.resource_affinity.iloc[0]);upper=edges[:-1]>=cut-1e-9
  for sc,sl,thr,lmb,k in scenarios:
   threshold_db=float(t.abr_at_peak_db) if np.isfinite(t.abr_at_peak_db) else thr
   r=range_m(t.peak,ts,sl,threshold_db)
   re=r[None,:]/(1+pavd[:,None]*r[None,:]) # relative clutter-limited acoustic radius; PAVD is not measured clutter noise
   d=(1-lmb)+lmb*(re**2/(1+re**2))
   c=np.exp(-k*t.clearance_m*pavd) # structural accessibility, not capture probability
   raw= Dm*w[None,:]
   vals={'food':raw.sum(1),'food_D':(raw*d).sum(1),'food_C':raw.sum(1)*c,'food_DC':(raw*d).sum(1)*c}
   for arm,v in vals.items():
    z_norm=norm(v);u=z_norm[upper].sum()
    summ.append(dict(forest=f,bat_key=b,scenario=sc,arm=arm,upper=u,support_mass=support_mass,width_weight_coverage=wc,stage_relative_weight=v.sum()/tot,climate_score=climate,threshold_db=threshold_db,threshold_source='measured ABR' if np.isfinite(t.abr_at_peak_db) else 'scenario'))
    if sc=='central':
     for j,score in enumerate(z_norm):
      rows.append(dict(forest=f,bat_key=b,arm=arm,height_lo_m=edges[j],height_hi_m=edges[j+1],pavd=pavd[j],upper=bool(upper[j]),conditional_mass=score,climate_score=climate,climate_layer_score=climate*score,climate_food_stage_index=climate*aff*v[j]/w.sum(),D_weighted=(raw*d).sum(1)[j]/max(raw.sum(1)[j],1e-300),C=c[j],support_mass=support_mass,width_weight_coverage=wc))
reg=pd.DataFrame(reg);S1=pd.DataFrame(summ);L=pd.DataFrame(rows);save(reg,'forest31_registered_support.csv');save(S1,'scenario_column_summary.csv.gz');save(L,'stage_3d_columns.csv.gz')
assert len(reg)==31*19 and not reg.duplicated(['forest','bat_key']).any()
assert np.allclose(L.groupby(['forest','bat_key','arm']).conditional_mass.sum(),1)
assert np.allclose(L.groupby(['forest','bat_key','arm']).climate_layer_score.sum(),L.groupby(['forest','bat_key','arm']).climate_score.first())
def contrast(q,feat,by):
 q=q[q.groupby(by).forest.transform('size')>=2]
 x=q[feat]-q.groupby(by)[feat].transform('mean');y=q.upper_share-q.groupby(by).upper_share.transform('mean');w=1/q.groupby(by).forest.transform('size')
 return np.sum(w*x*y)/np.sum(w*x*x) if np.sum(w*x*x)>1e-12 else np.nan,len(q),q[by].nunique(),float(np.average((x-y)**2,weights=w))
es=[];match=S1.merge(obs[['forest','bat_key','upper_share']],on=['forest','bat_key'],validate='many_to_one')
for (sc,arm),v in match.groupby(['scenario','arm']):
 for gate in ['all','high_width_and_height_support']:
  q=v if gate=='all' else v[v.width_weight_coverage.ge(.5)&v.support_mass.ge(.9)]
  for by in ['forest','bat_key']:
   beta,n,ng,mse=contrast(q,'upper',by)
   es.append(dict(scenario=sc,arm=arm,gate=gate,rows=len(q),forests=q.forest.nunique(),taxa=q.bat_key.nunique(),contrast=by,beta=beta,n_contrast=n,groups=ng,centered_mse=mse,raw_mse=((q.upper-q.upper_share)**2).mean()))
save(pd.DataFrame(es),'ecological_contrasts.csv')
a=S1.query("scenario=='central'").pivot(index=['forest','bat_key'],columns='arm',values='upper').reset_index()
a['D_shift']=a.food_D-a.food;a['C_shift']=a.food_C-a.food;a['joint_shift']=a.food_DC-a.food;save(a,'stage_shifts.csv')
print(pd.DataFrame(coverage).to_string(index=False))
print('registered columns',len(reg),'supported columns',len(a),'forests',a.forest.nunique(),'species',a.bat_key.nunique(),'matched',match.query("scenario=='central' and arm=='food'").shape[0])
print(pd.DataFrame(es).query("scenario=='central' and gate=='all'").to_string(index=False))
print('median absolute shifts',a[['D_shift','C_shift','joint_shift']].abs().median().to_dict())
print(mt.to_string(index=False))
# Insect panel: actual paired plot counts and measured layer openness in Apennines.
# No absolute climate there, never backfill a climatological score. Order-wide body lengths are independent priors.
A=I
pr=pd.read_csv(A/'prey_size_quantiles.csv')
local=pd.read_csv(A/'local_cases.csv')
order=['Coleoptera','Diptera','Hymenoptera','Lepidoptera']
def order_det(f,sl,thr,clutter):
 vals=[]
 for o in order:
  sz=pr.loc[pr.order.eq(o),'size_mm'].to_numpy()
  ts=np.clip(-30+40*np.log10(sz/10),-60,5)
  r=range_m(f,ts,sl,thr);re=r[None,:]/(1+clutter[:,None]*r[None,:])
  vals.append(np.mean(re**2/(1+re**2),axis=1))
 return np.array(vals).T
ir=[]
for a in local.to_dict('records'):
 # Open canopy percentage is measured, converted to an arbitrary obstruction index [0,1], not PAVD.
 clutter=1-np.array([a['l_Clear_canopy_%'],a['u_Clear_canopy_%']])/100
 counts=np.array([[a['l_'+o] for o in order],[a['u_'+o] for o in order]])
 clearance=np.sqrt(a['aspect_ratio']*a['mass_g']*.001*9.81/a['wing_loading_N_m2'])+4*a['wing_loading_N_m2']/(1.2*1.5*9.81)
 for sc,sl,thr,k in [('central',115,20,1),('weak_sound',105,35,1),('strong_sound',125,10,1),('strong_wing',115,20,2)]:
  dd=order_det(a['peak_frequency_khz'],sl,thr,clutter);cc=np.exp(-k*clearance*clutter)
  vv={'food':counts.sum(1),'food_D':(counts*dd).sum(1),'food_C':counts.sum(1)*cc,'food_DC':(counts*dd).sum(1)*cc}
  for arm,v in vv.items():
   if v.sum()>0:
    ir.append(dict(forest='Apennines',plot=a['Plot'],bat_key=a['bat'],scenario=sc,arm=arm,upper=norm(v)[1],upper_share=a['y'],count=a['n'],climate_score=np.nan,matched_bat_period=True,scope='4 sampled insect orders; plot openness scenario'))
insect=pd.DataFrame(ir);save(insect,'insect_same_period_plot_scenarios.csv')
out=[]
for (sc,arm),q in insect.groupby(['scenario','arm']):
 for by in ['plot','bat_key']:
  beta,n,ng,mse=contrast(q,'upper',by)
  out.append(dict(scenario=sc,arm=arm,rows=len(q),plots=q['plot'].nunique(),taxa=q.bat_key.nunique(),contrast=by,beta=beta,centered_mse=mse,n_contrast=n,groups=ng))
save(pd.DataFrame(out),'insect_plot_contrasts.csv')
# BDFFP: 1 sampled parasitoid group only, two real heights and 5km GEDI. Same-period evidence is absent.
# Bavarian: no exact layer heights; no stage model asserted.
parent=pd.read_csv(Q/'outputs/insect_two_layer_columns.csv.gz').query("model=='generic'")
ext=[]
for b,z in parent[parent.forest.eq('BDFFP')].groupby('bat_key'):
 if b not in g.index or not g.loc[b,'both_available']:continue
 t=g.loc[b];z=z.set_index('layer').loc[['lower','upper']]
 heights=np.array([1.8,22.]);pavd=E.loc['BDFFP',['p0','p4']].to_numpy(float)
 count=z.conditional_mass.to_numpy();d=order_det(t.peak,115,20,pavd)[:,2];c=np.exp(-t.clearance_m*pavd)
 for arm,v in {'food':count,'food_D':count*d,'food_C':count*c,'food_DC':count*d*c}.items():
  for j,score in enumerate(norm(v)):
   ext.append(dict(forest='BDFFP',bat_key=b,arm=arm,layer=['lower','upper'][j],height_m=heights[j],conditional_mass=score,climate_score=z.climate_score.iloc[j],climate_layer_score=z.climate_score.iloc[j]*score,matched_bat_period=False,scope='parasitoid families only; order-wide insect size scenario'))
save(pd.DataFrame(ext),'insect_bdffp_partial_columns.csv')
# Strict support, stage shifts, rank changes and uncertainty from equal-forest centered contrasts.
# This is a paired diagnostic, not cross-validated prediction or a confirmatory causal claim.
m0=match.query("scenario=='central'").pivot(index=['forest','bat_key','upper_share'],columns='arm',values='upper').reset_index()
fs=[]
for f,q in m0.groupby('forest'):
 if len(q)<2:continue
 y=q.upper_share-q.upper_share.mean();r={'forest':f,'taxa':len(q)}
 for arm in ['food','food_D','food_C','food_DC']:
  x=q[arm]-q[arm].mean();r[arm+'_mse']=float(np.mean((x-y)**2))
 r['joint_gain']=r['food_mse']-r['food_DC_mse'];fs.append(r)
fs=pd.DataFrame(fs);save(fs,'paired_forest_stage_effects.csv')
rng=np.random.default_rng(20261229);v=fs.joint_gain.to_numpy();b=rng.choice(v,size=(9999,len(v)),replace=True).mean(1)
pairs=[]
for f,q in pd.read_csv(O/'stage_shifts.csv').groupby('forest'):
 for i in range(len(q)):
  for j in range(i+1,len(q)):
   x=q.iloc[i];y=q.iloc[j]
   if abs(x.food-y.food)<1e-8:continue
   pairs.append(dict(forest=f,bat_a=x.bat_key,bat_b=y.bat_key,food_gap=x.food-y.food,joint_gap=x.food_DC-y.food_DC,reversal=(x.food-y.food)*(x.food_DC-y.food_DC)<0))
pairs=pd.DataFrame(pairs);save(pairs,'stage_pair_rank_shifts.csv.gz')
stats={'paired_forests':len(fs),'joint_gain_mean':float(v.mean()),'joint_gain_bootstrap_95':np.quantile(b,[.025,.975]).tolist(),'forests_positive':int((v>0).sum()),'rank_pairs':len(pairs),'rank_reversals':int(pairs.reversal.sum()),'width_coverage_median':float(S1.query("scenario=='central' and arm=='food'").width_weight_coverage.median()),'height_support_median':float(S1.query("scenario=='central' and arm=='food'").support_mass.median()),'insect_plots':int(insect['plot'].nunique()),'insect_taxa':int(insect.bat_key.nunique()),'bdffp_taxa':int(pd.DataFrame(ext).bat_key.nunique()) if ext else 0}
(O/'diagnostics.json').write_text(json.dumps(stats,indent=2))
print(stats);print(pd.DataFrame(out).query("scenario=='central'").to_string(index=False))

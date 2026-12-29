"""Compare observed behavioral stages, sensory preference and same-resource opportunity.
No causal forest calibration from experiments; no diet in common-resource projections.
"""
from pathlib import Path
import numpy as np,pandas as pd,json
from scipy.special import ndtr
from scipy.stats import spearmanr
P=Path(__file__).resolve().parent;B=P.parent;I=P/'inputs';O=P/'outputs';M=B/'forest31_macro_bridge_v1';Q=B/'forest31_3dsdm_v1';V=B/'forest31_stage_v3'
def save(d,n):d.to_csv(O/n,index=False,compression={'method':'gzip','mtime':0} if n.endswith('.gz') else None)
def alpha(f,temp=25,rh=70):
 f=np.asarray(f)*1e3;T=temp+273.15;T0=293.15;h=rh*10**(-6.8346*(273.16/T)**1.261+4.6151)
 o=24+4.04e4*h*(.02+h)/(.391+h);n=(T/T0)**(-.5)*(9+280*h*np.exp(-4.17*((T/T0)**(-1/3)-1)))
 return 8.686*f*f*(1.84e-11*(T/T0)**.5+(T/T0)**(-2.5)*(.01275*np.exp(-2239.1/T)/(o+f*f/o)+.1068*np.exp(-3352/T)/(n+f*f/n)))
def range_m(f,ts,sl,thr):
 lo=np.full(np.shape(ts),.001);hi=np.full(np.shape(ts),100.)
 for _ in range(45):
  r=(lo+hi)/2;sig=sl+ts-20-40*np.log10(r)-2*alpha(f)*r;lo=np.where(sig>=thr,r,lo);hi=np.where(sig>=thr,hi,r)
 return (lo+hi)/2
def safe_norm(v):return v/v.sum()
def cdf(z,h,s):return np.zeros_like(h) if z<=0 else ndtr((np.log(z)-np.log(h))/s)
# 1. Direct behavioral decomposition in M. daubentonii, correct-target attack is NOT acquisition.
t=pd.read_csv(I/'trawling_stage_counts.csv')
def stages(q):
 tt=q.trials.sum();a=q.attacks.sum();c=q.correct_target.sum(min_count=1)
 return dict(trials=int(tt),attacks=int(a),correct_target=float(c),attack_rate=a/tt,conditional_correct=c/a if a else np.nan,joint_correct=c/tt)
rows=[]
for (e,h,s),q in t.groupby(['experiment','target_height_cm','surface']):
 rows.append(dict(experiment=e,height_cm=h,surface=s,**stages(q)))
s=pd.DataFrame(rows);save(s,'trawling_stage_rates.csv')
gains=[]
for (e,h),q in s.groupby(['experiment','height_cm']):
 if h==10:continue
 a=q.set_index('surface').loc['water'];b=q.set_index('surface').loc['grass']
 # order-invariant two-factor difference decomposition; not causal mediation.
 upstream=(a.attack_rate-b.attack_rate)*(a.conditional_correct+b.conditional_correct)/2
 downstream=(a.conditional_correct-b.conditional_correct)*(a.attack_rate+b.attack_rate)/2
 diff=a.joint_correct-b.joint_correct;assert np.isclose(upstream+downstream,diff)
 gains.append(dict(experiment=e,height_cm=h,water_joint=a.joint_correct,grass_joint=b.joint_correct,difference=diff,attack_stage_difference=upstream,target_discrimination_difference=downstream,upstream_share=upstream/diff if abs(diff)>1e-9 else np.nan))
save(pd.DataFrame(gains),'trawling_stage_decomposition.csv')
# paired individual analysis for first-stage height gradients; no field individual IDs.
lab=t.query("experiment=='lab' and target_height_cm>=20").copy()
lab['attack_rate']=lab.attacks/lab.trials
lab['correct_rate']=lab.correct_target/lab.trials
u=lab.pivot(index=['individual','target_height_cm'],columns='surface',values=['attack_rate','correct_rate']).reset_index()
u.columns=['_'.join([str(a),str(b)]).strip('_') for a,b in u.columns];u['water_grass_attack_gap']=u.attack_rate_water-u.attack_rate_grass;u['water_grass_correct_gap']=u.correct_rate_water-u.correct_rate_grass
save(u,'trawling_individual_contrasts.csv')
# 2. Source Santana et al: 22 Piper species, three Carollia diet shares, matched scent, abundance.
# log1p food share response; evaluate common signal and interspecific selection contrasts separate.
d=pd.read_csv(I/'Carollia_pruneddiet_correct_names.csv');v=pd.read_csv(I/'Piper_ripefruit_VOCmeans_total_shannon_abundance.csv')
x=d.merge(v[['Species','abundance_salazar','total_emission','num_vocs','shannon','2-Heptanol']],on='Species',validate='one_to_one');batcols=list(d.columns[1:]);x['mean_share']=x[batcols].mean(axis=1)
x['log_emission']=np.log1p(x.total_emission);x['log_abundance']=np.log1p(x.abundance_salazar);x['heptanol_present']=x['2-Heptanol'].gt(0).astype(float)
# Include anonymous Piper_spD in source association only, never in forest taxonomic join.
rng=np.random.default_rng(20261229)
def resid(x,z):return x-z@np.linalg.lstsq(z,x,rcond=None)[0]
# plant-level conditional slope after rank transformation (rank partial correlation); permutation null conditional on abundance
def partial(q,resp,pred):
 from scipy.stats import rankdata
 a=rankdata(q[resp]);b=rankdata(q[pred]);c=np.column_stack([np.ones(len(q)),rankdata(q.log_abundance)])
 ar=resid(a,c);br=resid(b,c);r=float(ar@br/np.sqrt((ar@ar)*(br@br))) if (ar@ar)*(br@br)>0 else np.nan
 vals=[]
 for _ in range(4999):
  y=resid(rng.permutation(ar),c);den=np.sqrt((y@y)*(br@br));vals.append(y@br/den if den else np.nan)
 p=(1+np.sum(np.abs(vals)>=abs(r)))/5000
 return r,p
summary=[]
for bc in batcols:
 x['log_'+bc]=np.log1p(x[bc])
x['log_mean']=np.log1p(x.mean_share)
for j,b1 in enumerate(batcols):
 for b2 in batcols[j+1:]:
  x[b1+'_minus_'+b2]=x['log_'+b1]-x['log_'+b2]
targets=['log_mean']+['log_'+b for b in batcols]+[c for c in x if '_minus_' in c]
q=x.dropna(subset=['log_abundance'])
for resp in targets:
 for pred in ['num_vocs','shannon','log_emission','heptanol_present']:
  r,p=partial(q,resp,pred)
  loo=[]
  # deterministic leave-one plant rank partial correlations without permutation
  from scipy.stats import rankdata
  for k in q.index:
   a=q.drop(index=k);c=np.column_stack([np.ones(len(a)),rankdata(a.log_abundance)])
   aa=resid(rankdata(a[resp]),c);bb=resid(rankdata(a[pred]),c);den=np.sqrt(aa@aa*(bb@bb));loo.append(float(aa@bb/den) if den else np.nan)
  summary.append(dict(response=resp,trait=pred,plants=len(q),partial_rank_r=r,permutation_p=p,leave_one_min=np.nanmin(loo),leave_one_max=np.nanmax(loo)))
save(pd.DataFrame(summary),'piper_scent_diet_association.csv')
# Same-clade food portfolios: compare actual species-specific food shares on the same 22 plants.
over=[]
for j,b1 in enumerate(batcols):
 for b2 in batcols[j+1:]:
  a=safe_norm(x[b1].to_numpy());b=safe_norm(x[b2].to_numpy())
  over.append(dict(bat_a=b1,bat_b=b2,plants=len(x),overlap=np.minimum(a,b).sum(),spearman=spearmanr(a,b).statistic))
save(pd.DataFrame(over),'piper_diet_overlap.csv')
save(x[['Species','abundance_salazar','num_vocs','shannon','total_emission','2-Heptanol']+batcols],'piper_public_match.csv')
# 3. Same-resource 3-D projection on all trait-complete fruit taxa; no known diet.
traits=pd.read_csv(V/'outputs/global_stage_traits.csv.gz').set_index('bat_key')
fruit=traits.query("fruit19 or forest31_observed").query("forest31_observed and both_available and guild=='fruit'")
assert len(fruit)==15
R=pd.read_csv(Q/'inputs/fruit_resource_candidates.csv.gz')
E=pd.read_csv(M/'inputs/gedi_profiles.csv').query("support=='5km' and eligible").set_index('forest')
H=pd.read_csv(Q/'outputs/climate_scores31.csv.gz').set_index(['forest','bat_key'])
S=pd.read_csv(Q/'outputs/fruit_resource_support.csv').query("mode=='stature' and eligible")
br=pd.read_csv(M/'outputs/forest_species_bridge.csv.gz').query("method=='capture' and guild=='fruit'")
F=pd.read_csv(B/'forest31_diet3d_v2/outputs/forest31_coverage.csv')
# Registered 31 x 15 targets, distinguish missing resource/climate/GEDI.
reg=[];cols=[];summ=[];panels=['presence_union_15km','presence_union_5km','named_counts']
for panel in panels:
 for f in F.forest:
  ss=S[(S.forest==f)&S.panel.eq(panel)]
  for bat,r in fruit.iterrows():
   climate=H.loc[(f,bat),'climate_score'] if (f,bat) in H.index else np.nan
   reason='ok' if len(ss) and f in E.index and np.isfinite(climate) else 'no eligible resources' if not len(ss) else 'no GEDI or climate score'
   reg.append(dict(panel=panel,forest=f,bat_key=bat,reason=reason))
   if reason!='ok':continue
   z=R[R.forest.eq(f)&R.resource_panel.eq(panel)].dropna(subset=['log_stature','h','sigma','weight'])
   assert len(z)==ss.matched_plants.iloc[0]
   h=.8*z.h.to_numpy();sg=z.sigma.to_numpy();w=z.weight.to_numpy();rh=float(ss.rh99.iloc[0]);cut=rh/2
   edges=np.unique(np.r_[np.arange(0,31,5),cut]);edges=edges[edges<=30]
   raw=np.diff(np.stack([cdf(a,h,sg) for a in edges]),axis=0)*w[None,:]
   mid=(edges[:-1]+edges[1:])/2;dens=E.loc[f,['p'+str(i) for i in range(6)]].to_numpy(float)[np.floor(mid/5).astype(int)]
   width=z.fruit_width_mm.to_numpy();known=np.isfinite(width)&(width>0);width=np.where(known,width,20.);ts=np.clip(-20+40*np.log10(width/20),-50,5)
   r0=range_m(r.peak,ts,95,20 if not np.isfinite(r.abr_at_peak_db) else r.abr_at_peak_db)
   re=r0[None,:]/(1+dens[:,None]*r0[None,:]);D=.5+.5*re**2/(1+re**2);C=np.exp(-r.clearance_m*dens)
   vals={'resource':raw,'acoustic':raw*D,'wing':raw*C[:,None],'joint':raw*D*C[:,None]}
   for arm,u in vals.items():
    v0=u.sum(1);mass=safe_norm(v0);plant=safe_norm(u.sum(0));upper=edges[:-1]>=cut-1e-9
    summ.append(dict(panel=panel,forest=f,bat_key=bat,arm=arm,upper=mass[upper].sum(),weighted_mean_height=(mass*mid).sum(),resource_support=raw.sum()/w.sum(),diameter_coverage=raw[:,known].sum()/raw.sum(),weighted_access=u.sum()/raw.sum(),plants=len(z),climate_score=climate,plant_effective_n=1/np.sum(plant*plant)))
    if panel==panels[0]:
     for j,ma in enumerate(mass):
      cols.append(dict(forest=f,bat_key=bat,arm=arm,height_lo_m=edges[j],height_hi_m=edges[j+1],conditional_mass=ma,climate_score=climate,climate_layer_score=climate*ma,resource_stage_index=climate*v0[j]/w.sum()))
reg=pd.DataFrame(reg);su=pd.DataFrame(summ);co=pd.DataFrame(cols);save(reg,'fruit_same_resource_registry.csv');save(su,'fruit_same_resource_summary.csv.gz');save(co,'fruit_same_resource_3d.csv.gz')
assert np.allclose(co.groupby(['forest','bat_key','arm']).conditional_mass.sum(),1)
# Compare observed forest-centered gaps on exact same pairs. A universal resource baseline has zero sorting by design.
def pairs_of(q,id_col):
 from itertools import combinations
 for k,z in q.groupby(id_col):
  for (_,a),(_,b) in combinations(z.iterrows(),2):yield k,a,b
pr=[]
mm=su.merge(br[['forest','bat_key','upper_share']],on=['forest','bat_key'],validate='many_to_one')
for (pa,arm),q in mm.groupby(['panel','arm']):
 for f,a,b in pairs_of(q,'forest'):
  pr.append(dict(panel=pa,arm=arm,forest=f,bat_a=a.bat_key,bat_b=b.bat_key,observed_gap=a.upper_share-b.upper_share,modeled_gap=a.upper-b.upper))
pr=pd.DataFrame(pr);save(pr,'same_resource_observed_species_pairs.csv.gz')
def pair_summary(g):
 tie=np.abs(g.modeled_gap)<1e-9;non=np.abs(g.observed_gap)>1e-9;agree=(g.modeled_gap*g.observed_gap>0)&~tie&non
 return pd.Series(dict(pairs=len(g),forests=g.forest.nunique(),observed_non_tied=non.sum(),modeled_non_tied=(~tie).sum(),direction_agreement=agree.sum()/((~tie)&non).sum() if ((~tie)&non).any() else np.nan,median_abs_model_gap=np.median(abs(g.modeled_gap)),median_abs_obs_gap=np.median(abs(g.observed_gap))))
ps=pr.groupby(['panel','arm']).apply(pair_summary,include_groups=False).reset_index();save(ps,'same_resource_pair_summary.csv')
# compare exact observed pairs with previous documented-diet stage result, common 0–30 support.
old=pd.read_csv(V/'outputs/scenario_column_summary.csv.gz').query("scenario=='central' and arm=='food'")[['forest','bat_key','upper']]
new=su.query("panel=='presence_union_15km' and arm=='joint'")[['forest','bat_key','upper']]
o=old.merge(new,on=['forest','bat_key'],suffixes=('_documented_diet','_trait_only')).merge(br[['forest','bat_key','upper_share']],on=['forest','bat_key'])
oc=[]
for f,a,b in pairs_of(o,'forest'):
 oc.append(dict(forest=f,bat_a=a.bat_key,bat_b=b.bat_key,observed_gap=a.upper_share-b.upper_share,documented_diet_gap=a.upper_documented_diet-b.upper_documented_diet,trait_only_gap=a.upper_trait_only-b.upper_trait_only))
oc=pd.DataFrame(oc);save(oc,'same_pairs_diet_vs_trait.csv')
# 4. Independent experimental odor preference, two bats and two exact plants. Genus extrapolation separate stress test.
att=pd.read_csv(I/'fruit_attraction_counts.csv')
batpair=['artibeus_lituratus','carollia_perspicillata'];exactplants=['piper hispidum','ficus insipida']
orows=[];ocov=[];olayers=[]
for scope in ['exact_two_species','genus_extrapolation']:
 for panel in panels:
  for f in F.forest:
   st=S[(S.forest==f)&S.panel.eq(panel)]
   if st.empty or f not in E.index:continue
   z=R[R.forest.eq(f)&R.resource_panel.eq(panel)].dropna(subset=['h','sigma','weight']).copy()
   z['plant_genus']=z.plant.str.split().str[0]
   z=z[z.plant.isin(exactplants)] if scope=='exact_two_species' else z[z.plant_genus.isin(['piper','ficus'])]
   if set(z.plant_genus)!={'piper','ficus'}:continue
   h=.8*z.h.to_numpy();sg=z.sigma.to_numpy();w=z.weight.to_numpy();rh=float(st.rh99.iloc[0]);cut=rh/2
   edges=np.unique(np.r_[np.arange(0,31,5),cut]);edges=edges[edges<=30];upper=edges[:-1]>=cut-1e-9;mid=(edges[:-1]+edges[1:])/2
   raw=np.diff(np.stack([cdf(v,h,sg) for v in edges]),axis=0)*w[None,:]
   dens=E.loc[f,['p'+str(i) for i in range(6)]].to_numpy(float)[np.floor(mid/5).astype(int)]
   width=z.fruit_width_mm.to_numpy();ww=np.isfinite(width)&(width>0);ts=np.clip(-20+40*np.log10(np.where(ww,width,20)/20),-50,5)
   isp=z.plant_genus.eq('piper').to_numpy()
   for cond in ['oil_oil','fruit_fruit','oil_fruit','fruit_oil','pooled_attempts']:
    for bat in batpair:
     r=traits.loc[bat];a=att[att.bat_key.eq(bat)] if cond=='pooled_attempts' else att[att.bat_key.eq(bat)&att.assay.eq(cond)]
     p=a.piper_hispidum_attempts.sum()/(a.piper_hispidum_attempts.sum()+a.ficus_insipida_attempts.sum());odor=np.where(isp,p,1-p)
     climate=H.loc[(f,bat),'climate_score']
     if not np.isfinite(climate):continue
     r0=range_m(r.peak,ts,95,20);re=r0[None,:]/(1+dens[:,None]*r0[None,:]);D=.5+.5*re**2/(1+re**2);C=np.exp(-r.clearance_m*dens)
     # O = relative observed attraction, not probability of finding food; product O×D a deliberately uncalibrated scenario.
     for arm,m in {'resource':raw,'acoustic_wing':raw*D*C[:,None],'odor':raw*odor[None,:],'odor_acoustic_wing':raw*odor[None,:]*D*C[:,None]}.items():
      mm=safe_norm(m.sum(1));orows.append(dict(scope=scope,panel=panel,forest=f,bat_key=bat,assay=cond,arm=arm,piper_attraction=p,upper=mm[upper].sum(),mean_height=(mm*mid).sum(),plants=len(z),piper_plants=isp.sum(),ficus_plants=(~isp).sum(),climate_score=climate,retained_height=raw.sum()/w.sum()))
      if panel==panels[0] and cond=='oil_oil':
       for j,vv in enumerate(mm):olayers.append(dict(scope=scope,forest=f,bat_key=bat,arm=arm,height_lo_m=edges[j],height_hi_m=edges[j+1],conditional_mass=vv,climate_score=climate,climate_layer_score=climate*vv))
# don't assert source geographic transfer; one exact paired site may exist.
od=pd.DataFrame(orows);save(od,'experimental_odor_projection_summary.csv.gz');save(pd.DataFrame(olayers),'experimental_odor_3d_columns.csv.gz')
m=od.merge(br[['forest','bat_key','upper_share']],on=['forest','bat_key'],validate='many_to_one')
og=[]
for k,q in m.groupby(['scope','panel','forest','assay','arm']):
 if set(q.bat_key)!=set(batpair):continue
 a,b=q.set_index('bat_key').loc[batpair].itertuples()
 og.append(dict(zip(['scope','panel','forest','assay','arm'],k),observed_gap=a.upper_share-b.upper_share,model_gap=a.upper-b.upper,mean_height_gap=a.mean_height-b.mean_height))
odg=pd.DataFrame(og);save(odg,'experimental_odor_observed_pairs.csv')
# Exact scent trait matches in forest resource candidates only; no genus/scent transfer into other plants.
key=x[['Species','num_vocs','shannon','2-Heptanol']].copy();key['plant']=key.Species.str.lower().str.replace('_',' ',regex=False)
fm=R.merge(key,on='plant',validate='many_to_one');save(fm[['forest','resource_panel','plant','h','weight','num_vocs','shannon','2-Heptanol']],'forest_piper_scent_exact_matches.csv')
print('TRAWLING\n',pd.DataFrame(gains).to_string(index=False))
print('PIPER\n',pd.DataFrame(summary).query("response=='log_mean'").to_string(index=False));print(pd.DataFrame(over).to_string(index=False))
print('COMMON FRUIT\n',ps.to_string(index=False));print('matched original diet pairs',len(oc),'forests',oc.forest.nunique())
for arm in ['documented_diet','trait_only']:
 print(arm,'median abs model gap',np.median(abs(oc[arm+'_gap'])),'agreement',np.mean(oc.observed_gap*oc[arm+'_gap']>0))
print('ODOR\n',odg.query("panel=='presence_union_15km' and assay=='oil_oil'").to_string(index=False))

from pathlib import Path
import pandas as pd
import numpy as np
from scipy.optimize import minimize_scalar, minimize
from scipy.linalg import cho_factor, cho_solve
from scipy.stats import t, spearmanr
from itertools import combinations
import re,json
P=Path(__file__).parent; I=P/'inputs'; O=P/'outputs'; O.mkdir(exist_ok=True)
# Parse original Bhutan appendices. Numeric columns all printed, no imputation.
txt=(I/'bhutan.txt').read_text()
rows=[]
for num,sp,n in [(7,'Myotis siligorensis',43),(8,'Myotis longipes',8)]:
 block=txt.split(f'Appendix {num}. Individual morphological measurements')[1].split('TSN—Total number')[0]
 for line in block.splitlines():
  s=re.sub(r'^\s*Myotis\s+(?:siligorensis|longipes)\s*','',line)
  vals=re.findall(r'(?<![A-Za-z])\b\d+(?:\.\d+)?\b',s)
  if len(vals)!=10: continue
  idx=int(vals[0]); fa,hbl,hf,el,tib,m3,m4,m5,bw=map(float,vals[1:])
  rows.append(dict(source='Tshering2020',species=sp,region='SW Bhutan',sample=f'app{num}_{idx}',forearm_mm=fa,mc3_mm=m3,mc4_mm=m4,mc5_mm=m5,life_stage='mixed/unknown row',status='flag_mc5_exceeds_fa_by_gt_2mm' if m5>fa+2 else 'plausible',p31=np.nan,p32=np.nan,p51=np.nan,p52=np.nan))
 assert len([r for r in rows if r['species']==sp])==n
# Actual values from original source tables, manually transcribed, separate provenance.
def add(source,species,region,sample,fa,m3,m5,stage,status,**extras):
 rows.append(dict(source=source,species=species,region=region,sample=sample,forearm_mm=fa,mc3_mm=m3,mc5_mm=m5,life_stage=stage,status=status,**extras))
# Saikia 2025 two sets: unequal measurement vector lengths for montivagus: no individual pairing inferred.
add('Saikia2025_W_Himalayas_T4','Myotis himalaicus','India Uttarakhand','V/M/ERS/653',41.3,39.7,36.7,'adult male','plausible',mc4_mm=37.2,p31=14.1)
add('Saikia2025_W_Himalayas_T4','Myotis himalaicus','Pakistan Khyber Pakhtunkhwa','HNHM-MAM 99.14.5',41.7,38.7,35.7,'adult female','plausible',mc4_mm=36.8,p31=14.2)
add('Thapa_report_III_p9','Myotis muricola','Nepal Godawari','adult male',35,30,30,'adult male','historic field identification',mc4_mm=31,p31=11,p32=18,p51=9,p52=8.5)
add('Thapa_report_III_p7','Myotis nipalensis','Nepal Pharping','adult female',36,35,34,'adult female','conflicting FA text/table; historical species concept',mc4_mm=35,p31=10,p32=19,p51=9,p52=10)
b=pd.DataFrame(rows);b.to_csv(O/'asian_individual_bones.csv',index=False)
# Published means/summary not individual rows, not combined into individual regressions.
summ=pd.DataFrame([
 ['Saikia2025_DataDeficient_T1','Myotis longipes','India',4,36.6,33.9,32.9,'published mean'],
 ['Saikia2025_W_Himalayas_T4','Myotis bucharensis','source compilation',np.nan,41.4,38.6,35.6,'published mean; per-trait n 6–10'],
 ['Saikia2025_W_Himalayas_T4','Myotis longicaudatus','source compilation',np.nan,37.9,35.0,33.2,'published mean; per-trait n 15–20'],
 ['Thapa_report_III_p10','Myotis sicarius','Nepal Bajrabarahi',2,49.5,45,41.5,'means of 2 adult females; individual vectors unavailable'],
],columns=['source','species','region','n','forearm_mm','mc3_mm','mc5_mm','basis'])
summ.to_csv(O/'asian_published_bone_means.csv',index=False)
# Full-digit field candidate, no age specified; do not promote. Partial phalanx sums are not full digits.
pd.DataFrame([['Pasic_Mulaomerovic2016_T1','Myotis dasycneme','Bosnia Bijambare',48.8,69,61.2,'male; age unknown','single field D3 and D5, not a species mean']],columns=['source','species','region','forearm_mm','digit3_mm','digit5_mm','stage','basis']).assign(primary=False).to_csv(O/'full_digit_candidate.csv',index=False)
# Bhutan comparison: same study region, not same capture site, unknown row age.
bfits=[]
for label,g in [('all_reported',b[b.source.eq('Tshering2020')]),('plausible_only',b[b.source.eq('Tshering2020')&b.status.eq('plausible')])]:
 for trait in ['mc3_mm','mc5_mm','differential']:
  g=g.copy();y=np.log(g.mc3_mm)-np.log(g.mc5_mm) if trait=='differential' else np.log(g[trait])
  X=np.column_stack([np.ones(len(g)),np.log(g.forearm_mm)-np.log(g.forearm_mm).mean(),g.species.eq('Myotis longipes').astype(int)])
  beta=np.linalg.lstsq(X,y,rcond=None)[0]; se=np.sqrt(np.diag(np.linalg.inv(X.T@X)*np.sum((y-X@beta)**2)/(len(g)-3)))
  bfits.append([label,trait,len(g),int(g.species.eq('Myotis longipes').sum()),100*np.expm1(beta[-1]),100*np.expm1(beta[-1]-t.ppf(.975,len(g)-3)*se[-1]),100*np.expm1(beta[-1]+t.ppf(.975,len(g)-3)*se[-1])])
pd.DataFrame(bfits,columns=['panel','trait','n','n_longipes','percent_difference','nominal_ci_low','nominal_ci_high']).to_csv(O/'bhutan_adjusted_bone_contrast.csv',index=False)
# Global primary exact Myotis matrix, no promotion of candidates. 
m=pd.read_csv(I/'parent_myotis_species.csv'); v=pd.read_csv(I/'parent_myotis_vertical.csv'); food=pd.read_csv(I/'parent_myotis_food.csv'); resource=pd.read_csv(I/'parent_myotis_resource.csv')
m['new_metacarpal_records']=m.name.map(b.groupby('species').size()).fillna(0).astype(int)
m['new_metacarpal_plausible']=m.name.map(b[b.status.eq('plausible')].groupby('species').size()).fillna(0).astype(int)
m['new_bone_summary']=m.name.isin(summ.species)
m['new_full_candidate']=m.name.eq('Myotis dasycneme')
m['vertical_panels']=m.accepted_key.map(v.groupby('accepted_key').unit.nunique()).fillna(0).astype(int)
m['food_order_profile']=m.accepted_key.isin(food.accepted_key)
m['food_resource_profile']=m.accepted_key.isin(resource.bat)
m.to_csv(O/'global_myotis_matrix.csv',index=False)
# Use effort-corrected observed share to record direction; for finite model log rate ratio parent Jeffreys continuity correction.
z=v.merge(m,on='accepted_key',validate='many_to_one')
z['region']=np.select([z.landscape_id.isin(['Aargau','Apennines','Bavarian','Belarus_E1','Thayatal']),z.landscape_id.isin(['Makiling','Polillo_Sibulan'])],['Europe','Asia'],default='Americas')
z['joint']=z[['digit3_mm','digit5_mm','forearm_mm','peak_frequency_khz']].notna().all(axis=1)
z.to_csv(O/'vertical_species_panel.csv',index=False)
pairs=[]
for unit,g in z.groupby('unit'):
 for a,bb in combinations(g.sort_values('accepted_key').itertuples(),2):
  pairs.append(dict(unit=unit,landscape_id=a.landscape_id,method=a.method,region=a.region,species_a=a.accepted_key,species_b=bb.accepted_key,n_a=a.n,n_b=bb.n,diff_share=bb.upper_share-a.upper_share,diff_log_rate=bb.log_rate_ratio-a.log_rate_ratio,sign=int(np.sign(bb.upper_share-a.upper_share)),joint=a.joint and bb.joint))
p=pd.DataFrame(pairs);p.to_csv(O/'within_panel_pairs.csv',index=False)
rep=[]
for nmin in [1,5,10]:
 q=p[(p.n_a>=nmin)&(p.n_b>=nmin)]
 for (method,a,bb),g in q.groupby(['method','species_a','species_b']):
  # Within a landscape, multiple panels kept only if actual rank signals agree; ties cannot force agreement.
  dirs=g.groupby('landscape_id').sign.agg(lambda x: int(np.sign(x.sum())) if x.nunique()==1 else 0)
  if len(dirs)<2:continue
  diff=g.groupby('landscape_id').diff_log_rate.mean()
  nonzero=dirs[dirs.ne(0)]
  comparisons=list(combinations(nonzero,2));same=sum(x==y for x,y in comparisons)
  rep.append(dict(min_n=nmin,method=method,species_a=a,species_b=bb,landscapes=len(dirs),non_tie_landscapes=len(nonzero),comparisons=len(comparisons),same=same,opposite=len(comparisons)-same,rank_stability=same/len(comparisons) if comparisons else np.nan,range_gap=float(diff.max()-diff.min()),forest_directions=';'.join(f'{i}:{s}' for i,s in dirs.items())))
rp=pd.DataFrame(rep);rp.to_csv(O/'repeated_pair_rank.csv',index=False)
rank_summary=rp.groupby('min_n').agg(pairs=('species_a','size'),comparisons=('comparisons','sum'),same=('same','sum'),opposite=('opposite','sum'),mean_pair_stability=('rank_stability','mean'),median_gap_range=('range_gap','median')).reset_index();rank_summary.to_csv(O/'rank_summary.csv',index=False)
# Region-specific panel-fixed log-rate contrast models with species random intercept; unweighted profiles avoid acoustic-passes-as-independent.
# Standardized per unique species, complete cases and >=2 species with all covariates in a panel.
results=[];coefs=[];deletion=[]
vars=['digit3_mm','digit5_mm','forearm_mm','peak_frequency_khz']
def reml(y,X,s,obsvar=None):
 n,p=X.shape; assert n>p and np.linalg.matrix_rank(X)==p
 Z=(s[:,None]==s[None,:]).astype(float)
 def calc(logr,details=False):
  r=np.exp(logr);V=np.eye(n)+r*Z
  c=cho_factor(V); viX=cho_solve(c,X); viy=cho_solve(c,y); M=X.T@viX;beta=np.linalg.solve(M,X.T@viy);e=y-X@beta;rss=e@cho_solve(c,e);sig=rss/(n-p)
  obj=(n-p)*np.log(sig)+2*np.log(np.diag(c[0])).sum()+np.linalg.slogdet(M)[1]
  if details:return beta,np.sqrt(np.diag(np.linalg.inv(M)*sig)),r/(1+r),sig,rss
  return obj
 opt=minimize_scalar(calc,bounds=(-12,9),method='bounded');return calc(opt.x,True)
def model(label,q,nmin=1):
 q=q[q.joint & q.n.ge(nmin)].copy();q=q[q.groupby('unit').accepted_key.transform('nunique').ge(2)]
 if q.empty:return
 uq=q.drop_duplicates('accepted_key'); W=np.log(q[vars]); means=np.log(uq[vars]).mean(); sd=np.log(uq[vars]).std(ddof=0)
 W=(W-means)/sd
 D=pd.get_dummies(q.unit,drop_first=False,dtype=float)
 X=np.column_stack([D,W]); y=q.log_rate_ratio.to_numpy();sp=q.accepted_key.to_numpy()
 rank=np.linalg.matrix_rank(X); cond=np.linalg.cond(X); srank=np.linalg.matrix_rank(W.drop_duplicates())
 if len(uq)<=len(vars)+2 or len(q)<=X.shape[1] or rank<X.shape[1]:
  results.append(dict(panel=label,min_n=nmin,n=len(q),species=len(uq),forests=q.landscape_id.nunique(),units=q.unit.nunique(),condition=cond,status='insufficient independent species or rank'));return
 beta,se,icc,sig,rss=reml(y,X,sp); reduced=np.column_stack([D,W[['forearm_mm']]])
 br,ser,iccr,sigr,rssr=reml(y,reduced,sp)
 # descriptive marginal residual SS with same observed profiles, not inferential partial R2 / likelihood comparison
 SSE=float(np.sum((y-X@beta)**2));SSEr=float(np.sum((y-reduced@br)**2))
 results.append(dict(panel=label,min_n=nmin,n=len(q),species=len(uq),forests=q.landscape_id.nunique(),units=q.unit.nunique(),condition=cond,status='exploratory',species_icc=icc,resid_sd=np.sqrt(sig),relative_marginal_SSE_reduction_vs_forearm=1-SSE/SSEr))
 for i,var in enumerate(vars):
  j=D.shape[1]+i;coefs.append(dict(panel=label,min_n=nmin,term=var,beta=beta[j],se=se[j],nominal_low=beta[j]-1.96*se[j],nominal_high=beta[j]+1.96*se[j]))
 # leave-one-species sensitivity; standardized on full-cohort scales; omit when rank/support falls.
 for sp0 in uq.accepted_key:
  keep=q.accepted_key.ne(sp0)&q[q.accepted_key.ne(sp0)].groupby('unit').accepted_key.transform('nunique').ge(2).reindex(q.index,fill_value=False)
  h=q.loc[keep]; 
  if h.accepted_key.nunique()<=len(vars)+1:continue
  E=pd.get_dummies(h.unit,dtype=float); T=np.column_stack([E,W.loc[keep]])
  if len(h)<=T.shape[1] or np.linalg.matrix_rank(T)!=T.shape[1]:continue
  try:
   B,S,*_=reml(h.log_rate_ratio.to_numpy(),T,h.accepted_key.to_numpy())
   for k,var in enumerate(vars):deletion.append(dict(panel=label,min_n=nmin,deleted_species=sp0,term=var,beta=B[E.shape[1]+k]))
  except np.linalg.LinAlgError:pass
for nmin in [1,5,10]:
 model('all_matched_panels',z,nmin)
 for region,g in z.groupby('region'):model(region,g,nmin)
pd.DataFrame(results).to_csv(O/'vertical_hierarchical_models.csv',index=False);pd.DataFrame(coefs).to_csv(O/'vertical_hierarchical_coefficients.csv',index=False);pd.DataFrame(deletion).to_csv(O/'vertical_species_deletion.csv',index=False)
# Macro niche axis models on common complete observations, independently of local vertical.
# Compare multivariate climate centers, climate widths, and fine diet composition, controlling FA.
res=[];coef=[]
def mv(label,data,response):
 needed=data[vars].notna().all(axis=1)&np.isfinite(response).all(axis=1)
 q=data.loc[needed].copy();Y=np.asarray(response)[needed]
 if len(q)<8:res.append(dict(axis=label,species=len(q),status='insufficient'));return
 # Broad geographic domains used only for climate models; use exact realm grouped as Palearctic vs Americas vs other.
 if label.startswith('climate'):
  realm=np.select([q.realm.eq('Palearctic'),q.realm.str.contains('Nearctic|Neotropic',na=False)],['Palearctic','Americas'],default='other')
 else:realm=np.repeat('all',len(q))
 D=pd.get_dummies(realm,dtype=float);W=np.log(q[vars]); W=(W-W.mean())/W.std(ddof=0)
 Y=(Y-Y.mean(axis=0))/np.maximum(Y.std(axis=0),1e-12) if label.startswith('climate') else Y
 X=np.column_stack([D,W]);rank=np.linalg.matrix_rank(X)
 if len(q)<=rank+3 or rank<X.shape[1]:
  res.append(dict(axis=label,species=len(q),status='insufficient independent support',rank=rank));return
 def ss(A):
  B=np.linalg.lstsq(A,Y,rcond=None)[0];return np.sum((Y-A@B)**2)
 full=ss(X);base=ss(np.column_stack([D,W[['forearm_mm']]]))
 rr=dict(axis=label,species=len(q),status='exploratory',rank=rank,condition=np.linalg.cond(X),joint_partial_R2=1-full/base)
 for var in ['digit3_mm','digit5_mm','peak_frequency_khz']:
  r=ss(np.column_stack([D,W.drop(columns=var)]));rr['unique_'+var]=1-full/r
 res.append(rr)
cl=m[m.climate_primary.eq(True)].copy()
for label,cols in [('climate_center',['bio1_mean','bio12_mean','bio4_mean','bio15_mean']),('climate_width',['bio1_width','bio12_width','bio4_width','bio15_width'])]:mv(label,cl,cl[cols].to_numpy())
f=food.pivot_table(index='accepted_key',columns='prey_label',values='study_equal_weight_share',fill_value=0);f=f.div(f.sum(axis=1),axis=0);g=m.set_index('accepted_key').loc[m.set_index('accepted_key').index.intersection(f.index)].reset_index();mv('food_order_composition',g,np.sqrt(f.loc[g.accepted_key].to_numpy()))
pd.DataFrame(res).to_csv(O/'species_scale_niche_models.csv',index=False)
# Matched species support across climate, diet, vertical; no axis effect comparison on different cohorts.
q=m[m[vars].notna().all(axis=1)].copy()
q['vertical_primary']=q.vertical_panels.gt(0)
q['all_three']=q.climate_primary.eq(True)&q.food_order_profile&q.vertical_primary
q[['accepted_key','name','realm','climate_primary','food_order_profile','vertical_primary','all_three']].to_csv(O/'matched_axis_gate.csv',index=False)
z.groupby(['region','method']).agg(profiles=('accepted_key','size'),species=('accepted_key','nunique'),landscapes=('landscape_id','nunique'),joint_profiles=('joint','sum')).reset_index().to_csv(O/'regional_coverage.csv',index=False)
# Swiss supplementary guild panel: same plot/year paired layers, actual prey_n measured by layer. No species attribution.
s=pd.read_csv(I/'mammal_actv_sel.csv');t0=s[s.group.eq('SRE')].copy()
assert not t0.duplicated(['plot_id','year','bin_date','layer']).any()
# source prey and structure invariant across 4 nights per plot x year x layer
for c in ['prey_n','PAI_leafoff','CH_m','plant_cover']:
 assert t0.groupby(['plot_id','year','layer'])[c].nunique().max()==1
a=t0.groupby(['plot_id','year','layer']).agg(active=('n_active','sum'),effort=('total_bins','sum'),prey=('prey_n','first'),pai=('PAI_leafoff','first'),CH=('CH_m','first')).reset_index()
w=a.pivot(index=['plot_id','year'],columns='layer',values=['active','effort','prey','pai','CH']);w.columns=['_'.join(c) for c in w.columns];w=w.reset_index()
w['activity_logratio']=np.log((w.active_canopy+.5)/w.effort_canopy)-np.log((w.active_understorey+.5)/w.effort_understorey)
w['prey_logratio']=np.log(w.prey_canopy/w.prey_understorey);w['pai_logratio']=np.log(w.pai_canopy/w.pai_understorey)
w.to_csv(O/'swiss_sre_plot_year.csv',index=False)
xx=np.column_stack([np.ones(len(w)),w.prey_logratio,w.pai_logratio,pd.get_dummies(w.year,drop_first=True,dtype=float)])
yy=w.activity_logratio.to_numpy();B=np.linalg.lstsq(xx,yy,rcond=None)[0];rng=np.random.default_rng(20261229)
ids=w.plot_id.unique();groups={p:np.where(w.plot_id.eq(p))[0] for p in ids};draw=[]
for i in range(1999):
 idx=np.concatenate([groups[p] for p in rng.choice(ids,len(ids),replace=True)]);draw.append(np.linalg.lstsq(xx[idx],yy[idx],rcond=None)[0])
ci=np.quantile(draw,[.025,.975],axis=0);pd.DataFrame(dict(term=['intercept','prey_logratio','pai_logratio','year'],beta=B,boot_low=ci[0],boot_high=ci[1],n_plot_year=len(w),n_plots=len(ids))).to_csv(O/'swiss_sre_paired_resource_model.csv',index=False)
summary=dict(global_myotis_species=len(m),primary_digit_pairs=int(m[['digit3_mm','digit5_mm']].notna().all(axis=1).sum()),asian_individual_rows=len(b),asian_bhutan_rows=int(b.source.eq('Tshering2020').sum()),flagged_bhutan=int(b.status.str.startswith('flag').sum()),asian_published_means=len(summ),new_full_digit_candidates=1,vertical_profiles=len(v),vertical_landscapes=v.landscape_id.nunique(),vertical_species=v.accepted_key.nunique(),joint_profiles=int(z.joint.sum()),joint_species=z[z.joint].accepted_key.nunique(),same_panel_pairs=len(pd.read_csv(O/'within_panel_pairs.csv')),swiss_plots=len(ids),swiss_plot_years=len(w),swiss_SRE_night_layer_rows=len(t0),swiss_SRE_active=int(t0.n_active.sum()),species_identified_new_swiss=0,all_three_axis_matched_species=int(q.all_three.sum()),resource_length_species=resource[resource.metric.eq('log_length_mm')].bat.nunique())
(O/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2));print(pd.DataFrame(bfits).to_string(index=False));print(rank_summary.to_string(index=False));print(pd.DataFrame(results).to_string(index=False));print(pd.DataFrame(res).to_string(index=False));print(pd.read_csv(O/'swiss_sre_paired_resource_model.csv').to_string(index=False))

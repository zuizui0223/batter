"""Correct site/time joins; direct comparison of locally measured food and allocation.
No predictive gates. Small matched cohort, literal archived taxonomic keys.
"""
from pathlib import Path
import sys,itertools
import numpy as np,pandas as pd
from scipy.linalg import null_space
from scipy.stats import t
from scipy.optimize import minimize_scalar
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parent))
from v27.common import raw,rate
# Do not add the three-layer Salto records to the binary DB; use low/high exactly once.
m=pd.read_csv(p/'morro_paired_source.csv')
s=pd.read_csv(p/'salto_stratum_source.csv')
b=pd.read_csv(p/'bernard_table1_selected.csv')
a=[]
for _,r in m.iterrows():
 a.append(('Morro_do_Elefante',r.sp,2005,r.m_Ficus,r.m_Cecropia,r.m_Piper,'10.1515/mamm.2011.021','Table 3'))
for _,r in s.query("stratum=='pooled'").iterrows():
 a.append(('SaltoMorato',r.sp,'2013-2014',r.Ficus,r.Cecropia,r.Piper,'10.1002/oik.11609','author matrix, pooled strata'))
for _,r in b.iterrows():
 a.append(('BDFFP',r.taxon_key,'1996-1997',r.ficus_1+r.ficus_2,r.cecropia,r.piper_1+r.piper_2+r.piper_3+r.piper_4,'10.1590/S0101-81752002000100016','Table 1 pp.176-177 columns 1-7'))
food=pd.DataFrame(a,columns=['landscape_id','taxon_key','period','ficus','cecropia','piper','diet_doi','locator'])
food['food_upper']=food.ficus+food.cecropia;food['food_total']=food.food_upper+food.piper
food['food_index']=food.food_upper/food.food_total
cap=raw.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>=5")
cap=cap[cap.landscape_id.isin(food.landscape_id.unique())]
cols=['landscape_id','taxon_key','panel_id','lower_count','upper_count','count_total','effort_ratio','source_url']
x=food.merge(cap[cols],on=['landscape_id','taxon_key'],how='left',validate='one_to_one',indicator=True)
x['join_status']=np.where(x._merge.eq('both'),'same campaign literal taxon','not joined')
# Pooled Salto exact match for 8+ taxa. Do not silently alter Vampyressa spelling.
x['upper_share']=rate(x.upper_count,x.count_total,x.effort_ratio)/100
x.to_csv(p/'site_diet_capture_registry.csv',index=False)
d=x.query("_merge=='both' and food_total>0").copy()
d=d[d.groupby('taxon_key').landscape_id.transform('nunique')>=2].sort_values(['landscape_id','taxon_key']).reset_index(drop=True)
assert d.landscape_id.nunique()==3 and d.taxon_key.nunique()==5 and len(d)==11
# Verify count comparisons within matched capture tables from original library.
for _,r in m.iterrows():
 for f,lo,up in [('Morro_do_Elefante',r.m_low,r.m_high),('SaltoMorato',r.s_low,r.s_high)]:
  z=d[(d.landscape_id==f)&(d.taxon_key==r.sp)].iloc[0]
  assert (z.lower_count,z.upper_count)==(lo,up)
d['eta']=np.log((d.upper_count+.5)/(d.lower_count+.5))-np.log(d.effort_ratio)
d.to_csv(p/'repeated_species_input.csv',index=False)
# Rank and spacing in every comparable forest pair. Compare signed gaps on the
# same species orientation; absolute gaps for conserved order only separately.
rows=[]
for (fa,u),(fb,v) in itertools.combinations(d.groupby('landscape_id'),2):
 h=u.merge(v,on='taxon_key',suffixes=('_a','_b'))
 for i,j in itertools.combinations(range(len(h)),2):
  a,c=h.iloc[i],h.iloc[j]
  y1=a.eta_a-c.eta_a;y2=a.eta_b-c.eta_b
  dx1=a.food_index_a-c.food_index_a;dx2=a.food_index_b-c.food_index_b
  pa=a.upper_share_a-c.upper_share_a;pb=a.upper_share_b-c.upper_share_b
  rows.append(dict(forest_a=fa,forest_b=fb,sp1=a.taxon_key,sp2=c.taxon_key,rank_same=bool(pa*pb>0),gap_a=abs(pa),gap_b=abs(pb),delta_abs_gap=abs(pb)-abs(pa),food_gap_a=abs(dx1),food_gap_b=abs(dx2),delta_food_gap=abs(dx2)-abs(dx1),delta_signed_logodds=y2-y1,delta_signed_food=dx2-dx1))
pairs=pd.DataFrame(rows);pairs.to_csv(p/'same_pair_changes.csv',index=False)
# Use species and forest fixed intercepts (not independent dyads). Contrasts
# remove means; only within-species change relative to species sampled together
# identifies the slope. High/low fringe counts approximate Gaussian.
D=np.column_stack([pd.get_dummies(d.landscape_id,dtype=float),pd.get_dummies(d.taxon_key,dtype=float)])
Q=null_space(D.T).T
Y=Q@d.eta
U=d.upper_count.to_numpy();L=d.lower_count.to_numpy();n=U+L
rng=np.random.default_rng(20261221)
def calc(x,rho,extra=0):
 V=(1/(U+.5)+1/(L+.5))*(1+(n-1)*rho)
 A=(Q*V)@Q.T+np.eye(len(Y))*extra
 W=np.linalg.inv(A);z=Q@x
 denom=z@W@z
 beta=z@W@Y/denom; e=Y-z*beta
 obj=np.linalg.slogdet(A)[1]+np.log(denom)+e@W@e
 return beta,1/np.sqrt(denom),obj
fits=[]
for rho in [0,.02,.10,.144]:
 xx0=d.food_index.to_numpy()
 opt=minimize_scalar(lambda ex:calc(xx0,rho,ex)[2],bounds=(0,20),method='bounded')
 extra=opt.x if opt.fun<calc(xx0,rho,0)[2] else 0
 beta,se,_=calc(xx0,rho,extra);crit=t.ppf(.975,len(Y)-1)
 # Sensitivity of slope to uncertain diet occurrence fractions; the beta-draw
 # distribution does not give a formal errors-in-variables confidence interval.
 draws=rng.beta(d.food_upper.to_numpy()+.5,d.food_total.to_numpy()-d.food_upper.to_numpy()+.5,size=(10000,len(d)))
 slopes=np.array([calc(xx,rho,extra)[0] for xx in draws])
 fits.append(dict(rho=rho,n=len(d),species=d.taxon_key.nunique(),forests=d.landscape_id.nunique(),contrast_df=len(Y),residual_df=len(Y)-1,extra_variance=extra,beta_per_unit_food_index=beta,beta_per_10pp=beta/10,lo_per_10pp=(beta-crit*se)/10,hi_per_10pp=(beta+crit*se)/10,diet_draw_median=np.median(slopes)/10,diet_draw_lo=np.quantile(slopes,.025)/10,diet_draw_hi=np.quantile(slopes,.975)/10,diet_draw_positive=(slopes>0).mean()))
pd.DataFrame(fits).to_csv(p/'within_species_diet_association.csv',index=False)
# Species-level signed shifts, avoiding dependent dyad estimates.
c=[]
for (fa,u),(fb,v) in itertools.combinations(d.groupby('landscape_id'),2):
 h=u.merge(v,on='taxon_key',suffixes=('_a','_b'))
 for _,r in h.iterrows():
  c.append(dict(forest_a=fa,forest_b=fb,taxon_key=r.taxon_key,delta_food=r.food_index_b-r.food_index_a,delta_upper_share=r.upper_share_b-r.upper_share_a,delta_logodds=r.eta_b-r.eta_a))
pd.DataFrame(c).to_csv(p/'species_changes.csv',index=False)
print('registry',len(x),'joined',len(x.query("_merge=='both'")),'repeated',len(d))
print(pairs.to_string(index=False));print(pd.DataFrame(fits).round(4).to_string(index=False))

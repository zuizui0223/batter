"""Descriptive macro niche axes versus traits; matched species and explicit denominators."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import rankdata
from scipy.linalg import solve_triangular,cholesky
P=Path(__file__).resolve().parent;O=P/'outputs'
d=pd.read_csv(O/'global_species_matrix.csv.gz',low_memory=False)
Xtraits=['mass_g','forearm_mm','digit3_mm','digit5_mm','digit_ratio','aspect_ratio','wing_loading_N_m2','peak_frequency_khz','call_bandwidth_khz','call_duration_ms']
D=['diet_invertebrate_pct','diet_vert_endo_pct','diet_vert_ecto_pct','diet_fish_pct','diet_vert_unknown_pct','diet_scavenge_pct','diet_fruit_pct','diet_nectar_pct','diet_seed_pct','diet_plantother_pct']
dietout=['diet_invertebrate_pct','diet_fruit_pct','diet_nectar_pct','diet_vertebrates_pct','diet_effective_categories']
C=[f'bio{z}_{v}' for z in [1,4,12,15] for v in ['q50','width']]
cty=[x for x in C if x.endswith('q50')]; cwid=[x for x in C if x.endswith('width')]
for c in Xtraits:d['log_'+c]=np.log(d[c].where(d[c]>0))
# Coarse diet category from actual proportions, not independently assigned guild.
m=d[D].to_numpy(); ma=np.where(np.isfinite(m),m,-1).max(1)
d['dominant_diet']=np.where(d.diet_primary & (ma>=70),np.array(D)[np.argmax(np.nan_to_num(m,nan=-1),axis=1)],'mixed_or_unknown')
d.loc[~d.diet_primary,'dominant_diet']='unknown'
def save(x,n):pd.DataFrame(x).to_csv(O/n,index=False)
coverage=[]
for c in ['climate_primary','diet_primary','complete_climate_diet']+Xtraits+['documented_food_labels','documented_food_evidence_units','tree_fruit_share','foraging_group']:
 m=d[c].eq(True) if c in ['climate_primary','diet_primary','complete_climate_diet'] else d[c].notna()
 for name,q in [('all',d.index==d.index),('joint',d.complete_climate_diet)]:
  s=d[m&q];coverage.append(dict(variable=c,cohort=name,n=len(s),families=s.family.nunique(),genera=s.genus.nunique()))
save(coverage,'coverage.csv')
f=d.groupby('family').agg(species=('accepted_key','size'),range_matched=('phylacine_name','count'),climate=('climate_primary','sum'),diet=('diet_primary','sum'),joint=('complete_climate_diet','sum'),digit=('digit3_mm','count'),peak=('peak_frequency_khz','count'),food_labels=('documented_food_labels','count')).reset_index()
save(f,'family_coverage.csv')
guild=[]
for n,g in d[d.complete_climate_diet].groupby('dominant_diet'):
 for v in C+dietout+Xtraits:
  z=g[v].dropna()
  if len(z):guild.append(dict(dominant_diet=n,variable=v,n=len(z),median=z.median(),q25=z.quantile(.25),q75=z.quantile(.75)))
save(guild,'diet_group_summary.csv')
# Detailed coverage of documented resource identities; not a measure of true niche breadth.
food=[]
for n,g in d.groupby('family'):
 z=g.dropna(subset=['documented_food_labels'])
 if len(z):food.append(dict(family=n,n=len(z),median_labels=z.documented_food_labels.median(),median_evidence_units=z.documented_food_evidence_units.median(),max_labels=z.documented_food_labels.max()))
save(food,'food_documentation.csv')
# Pairwise partial rank correlations. All controls computed in each exact cohort.
def resid(a,Z):
 return a-Z@np.linalg.lstsq(Z,a,rcond=None)[0] if Z.shape[1] else a
def groupgate(q,group):
 if group=='none':return q.copy()
 return q[q.groupby(group).accepted_key.transform('size')>=2].copy()
def effect(q,x,y,control,group='none'):
 q=groupgate(q,group)
 n=len(q); k=q[group].nunique() if group!='none' else 0
 if n<25 or (group!='none' and k<5):return n,k,np.nan,np.nan
 zz=np.column_stack([rankdata(q[x]),rankdata(q[y])]).astype(float)
 if group!='none':
  zz-=pd.DataFrame(zz).groupby(q[group].to_numpy()).transform('mean').to_numpy()
 if control:
  m=rankdata(q.mass_g).astype(float)
  if group!='none':m-=pd.Series(m).groupby(q[group].to_numpy()).transform('mean').to_numpy()
  Z=np.column_stack([np.ones(n),m]);zz=resid(zz,Z)
 g=np.std(zz,axis=0)
 return n,k,np.corrcoef(zz.T)[0,1] if g.min()>1e-10 else np.nan, float(g.min())
pairs=[]
for x in Xtraits:
 for y in C+dietout:
  masks={'matched_primary':d.complete_climate_diet,
         'domain_available':d.climate_primary if y in C else d.diet_primary,
         'relaxed_range5':d.climate_cells.ge(5)&d.diet_primary,
         'strict_range30':d.climate_cells.ge(30)&d.diet_primary}
  for cohort,mask in masks.items():
   q=d[mask].dropna(subset=[x,y]+(['mass_g'] if x!='mass_g' else [])).copy()
   for group,ctrl,method in [('none',False,'raw'),('none',x!='mass_g','mass_adjusted'),('family',x!='mass_g','family_adjusted'),('genus',x!='mass_g','genus_adjusted')]:
    n,ng,b,sd=effect(q,x,y,ctrl,group)
    pairs.append(dict(cohort=cohort,trait=x,niche=y,method=method,n=n,groups=ng,rho=b,residual_sd_min=sd))
# Climate breadth and trophic breadth relationship on matched sample; simple descriptive control.
for x in cwid+cty:
 for y in dietout:
  q=d[d.complete_climate_diet].dropna(subset=[x,y,'mass_g'])
  for group,ctrl,method in [('none',False,'raw'),('none',True,'mass_adjusted'),('family',True,'family_adjusted'),('genus',True,'genus_adjusted')]:
   n,ng,b,sd=effect(q,x,y,ctrl,group)
   pairs.append(dict(cohort='matched_primary',trait=x,niche=y,method=method,n=n,groups=ng,rho=b,residual_sd_min=sd))
save(pairs,'pairwise.csv')
# Multivariate niche variance: same rows and fixed definition in each trait group.
tree=np.load(O/'phylo_cor.npz'); ix={k:i for i,k in enumerate(tree['accepted_key'])}; cor=tree['cor']
assert np.allclose(cor,cor.T) and np.allclose(cor.diagonal(),1)
blocks={'mass':['mass_g'],'forearm':['forearm_mm'],'digits':['digit3_mm','digit5_mm'],'geometry':['aspect_ratio','wing_loading_N_m2'],'peak':['peak_frequency_khz'],'voice':['peak_frequency_khz','call_bandwidth_khz','call_duration_ms'],'digits_geometry':['digit3_mm','digit5_mm','aspect_ratio','wing_loading_N_m2'],'digits_peak':['digit3_mm','digit5_mm','peak_frequency_khz'],'all':['digit3_mm','digit5_mm','aspect_ratio','wing_loading_N_m2','peak_frequency_khz','call_bandwidth_khz','call_duration_ms']}
def normalize(a):
 a=np.asarray(a,float);s=a.std(axis=0);return (a-a.mean(axis=0))/np.where(s>1e-12,s,1)
def design(q,traits,group,base_mass=True):
 n=len(q); Z=[np.ones(n)]
 if group!='none':Z.extend(pd.get_dummies(q[group],drop_first=True,dtype=float).to_numpy().T)
 if base_mass:Z.append(normalize(np.log(q.mass_g.to_numpy())[:,None])[:,0])
 X=normalize(np.log(q[traits].to_numpy()))
 return np.column_stack(Z),X
fits=[]
for scenario,mask in [('matched_primary',d.complete_climate_diet),('range5',d.climate_cells.ge(5)&d.diet_primary),('range30',d.climate_cells.ge(30)&d.diet_primary),('diet_all_certainties',d.climate_primary&d[D].notna().all(axis=1))]:
 for label,traits in blocks.items():
  q0=d[mask].dropna(subset=list(dict.fromkeys(traits+['mass_g']+C+D))).copy()
  for method,g in [('raw','none'),('family_FE','family'),('genus_FE','genus'),('phylo_lambda0.5','none'),('phylo_lambda1','none')]:
   q=groupgate(q0,g);n=len(q);base=dict(scenario=scenario,trait_set=label,method=method,n=n,families=q.family.nunique(),genera=q.genus.nunique())
   if n<25 or (g!='none' and q[g].nunique()<5):continue
   Yc=normalize(q[C]);Yd=np.sqrt(q[D].to_numpy()/100.)
   Y=np.column_stack([Yc,Yd]);base_mass=label!='mass';Z,X=design(q,traits,g,base_mass)
   if method.startswith('phylo'):
    # tree estimates with fixed lambda, tiny nugget for numerical stability only at lambda=1.
    a=np.array([ix[k] for k in q.accepted_key]); rr=cor[np.ix_(a,a)]; lam=float(method.split('lambda')[1]); H=lam*rr+(1-lam+1e-8)*np.eye(n)
    L=cholesky(H,lower=True);Y=solve_triangular(L,Y,lower=True);Z=solve_triangular(L,Z,lower=True);X=solve_triangular(L,X,lower=True)
    inter=solve_triangular(L,np.ones((n,1)),lower=True)
   else:inter=np.ones((n,1))
   A=np.column_stack([Z,X]);rank=np.linalg.matrix_rank(A)
   if rank< A.shape[1] or n-rank<8:continue
   r0=resid(Y,inter);rb=resid(Y,Z);rf=resid(Y,A)
   for dom,sl in [('climate_all',slice(0,8)),('climate_center',[0,2,4,6]),('climate_width',[1,3,5,7]),('diet_composition',slice(8,18))]:
    s0=(r0[:,sl]**2).sum();sb=(rb[:,sl]**2).sum();sf=(rf[:,sl]**2).sum()
    if s0<=1e-12 or sb<=1e-12:continue
    fits.append(dict(**base,domain=dom,base_r2=1-sb/s0,full_r2=1-sf/s0,increment=(sb-sf)/s0,partial_r2=1-sf/sb,rank=rank))
save(fits,'joint_niche_variance.csv')
# All congeneric dyads (dependent, descriptive only), not evidence of local coexistence.
q=d[d.complete_climate_diet].dropna(subset=C+D).copy().reset_index(drop=True)
YC=normalize(q[C]);YD=np.sqrt(q[D].to_numpy()/100)
dy=[]
for g,ii in q.groupby('genus').groups.items():
 ii=list(ii)
 for j,i in enumerate(ii):
  for k in ii[j+1:]:
   dy.append(dict(genus=g,key_a=q.accepted_key[i],key_b=q.accepted_key[k],family=q.family[i],climate_distance=np.linalg.norm(YC[i]-YC[k]),diet_hellinger=np.linalg.norm(YD[i]-YD[k])/np.sqrt(2)))
dy=pd.DataFrame(dy);save(dy,'congeneric_niche_distances.csv.gz')
# fixed distance bins (global standardized climate axes) and summaries of dietary divergence
dy['climate_distance_bin']=pd.cut(dy.climate_distance,[-1,1,2,4,8,np.inf],labels=['<=1','1-2','2-4','4-8','>8'])
save(dy.groupby('climate_distance_bin',observed=True).agg(pairs=('diet_hellinger','size'),genera=('genus','nunique'),median_diet_distance=('diet_hellinger','median'),share_diet_distance_ge_0_5=('diet_hellinger',lambda z:(z>=.5).mean())).reset_index(),'congeneric_distance_summary.csv')
print('PASS pairs',len(pairs),'fits',len(fits),'congeneric',len(dy),flush=True)

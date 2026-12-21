"""Source-bound height evidence and within-Amana habitat association; no transfer of fruit heights."""
from pathlib import Path
import sys, sqlite3, itertools
import pandas as pd
import numpy as np
from scipy.linalg import null_space
from scipy.stats import norm
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parent/'v27'))
from common import z
png=pd.read_csv(p/'png_ripe_plant_audit.csv')
b=pd.read_csv(p/'borneo_crop_heights.csv')
a=png[png.primary].copy()
assert len(a)==830 and a.taxon.nunique()==157 and a.site.nunique()==59
assert len(b)==43 and b.strict_name.sum()==42
bounds=pd.read_csv(p/'png_height_bounds.csv')
assert len(bounds)==14
# Raw source audit retained including primary exclusion flags; no imputation of heights/abundance.
# Same campaign annex: low water only; high nets missing in flooded high-water habitats.
c=sqlite3.connect(':memory:')
c.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
d=pd.read_sql("SELECT panel_id,taxon_original,layer,count,effort,source_blob FROM native_observations WHERE view_id='amana_capture_annex' AND panel_id IN ('tf_dry','igapo_dry','varzea_dry')",c)
# Fig2 and discussion feeding guilds; narrow core excludes species using alternative main fruit genera.
keys={'Artibeus planirostris':('artibeus_planirostris',1,1),'Artibeus lituratus':('artibeus_lituratus',1,1),'Artibeus obscurus':('artibeus_obscurus',1,1),'Platyrrhinus helleri':('platyrrhinus_helleri',1,1),'Uroderma bilobatum':('uroderma_bilobatum',1,1),'Vampyricus brocki':('vampyriscus_brocki',1,1),'Carollia perspicillata':('carollia_perspicillata',0,1),'Carollia castanea':('carollia_castanea',0,1),'Rhinophylla pumilio':('rhinophylla_pumilio',0,0),'Sturnira tildae':('sturnira_tildae',0,0)}
g=pd.DataFrame([(k,*v) for k,v in keys.items()],columns=['taxon_original','taxon_key','canopy_guild','core_guild'])
d=d.merge(g,on='taxon_original',validate='many_to_one')
assert not d.duplicated(['panel_id','taxon_original','layer']).any()
d=d.pivot(index=list(g.columns)+['panel_id','source_blob'],columns='layer',values=['count','effort']).reset_index()
d.columns=['_'.join(x).strip('_') for x in d.columns]
d=d.merge(pd.read_csv(p/'amana_resource.csv'),on='panel_id',validate='many_to_one')
d=d.merge(pd.read_csv(p/'wing_coverage.csv')[['taxon_key','v42','origin']],on='taxon_key',validate='many_to_one')
d['n']=d.count_high+d.count_low
d['r']=d.effort_high/d.effort_low
assert np.allclose(d.r,.3)
d['upper_use']=d.count_high/(d.count_high+d.r*d.count_low)
d['y']=np.log((d.count_high+.5)/(d.count_low+.5))-np.log(d.r)
d['flooded']=1-d.understory_core_fruiting_detected
d.to_csv(p/'amana_matched_rows.csv',index=False)
# Conditional association: species FE removes stable morphology, habitat FE removes mean habitat shifts.
# Additional flood x wing interaction tests whether trait-dependent plasticity explains the guild contrast.
# Known-count working variance with overdispersion sensitivity; intervals conditional on these habitats.
res=[]; dyads=[]
for cut in [5,2,1]:
 for core in [True,False]:
  for wing in [False,True]:
   s=d[(d.n>=cut)&((d.core_guild==1)| (not core))].copy()
   if wing:s=s[s.v42.notna()].copy()
   s=s[s.groupby('taxon_key').taxon_key.transform('size')>=2].copy()
   if len(s)==0:continue
   G=pd.get_dummies(s.taxon_key,dtype=float).to_numpy()
   H=pd.get_dummies(s.panel_id,dtype=float).to_numpy()
   base=np.column_stack([G,H])
   x=(s.canopy_guild*s.flooded).to_numpy()
   if wing:
    xw=(np.log(s.v42/s.v42.median())*s.flooded).to_numpy()
    base=np.column_stack([base,xw])
   for rho in [0,.02,.1]:
    var=(1/(s.count_high+.5)+1/(s.count_low+.5))*(1+(s.n-1)*rho)
    w=1/np.sqrt(var.to_numpy())
    Q=null_space((base*w[:,None]).T)
    xx=Q.T@(x*w); yy=Q.T@(s.y.to_numpy()*w)
    estimable=bool(xx@xx>1e-10)
    if estimable:
     est=float(xx@yy/(xx@xx)); se=float(1/np.sqrt(xx@xx))
    else:est=se=np.nan
    res.append(dict(min_n=cut,core=core,wing_interaction=wing,rho=rho,rows=len(s),species=s.taxon_key.nunique(),habitats=s.panel_id.nunique(),residual_dimension=len(xx),estimable=estimable,beta=est,lo=est-1.96*se,hi=est+1.96*se))
 # signed gaps of all repeated cross-guild dyads, never treat pair rows as independent
 s=d[(d.n>=cut)&(d.core_guild==1)]
 for sp1,sp2 in itertools.product(s[s.canopy_guild==1].taxon_key.unique(),s[s.canopy_guild==0].taxon_key.unique()):
  q=s[s.taxon_key==sp1].merge(s[s.taxon_key==sp2],on='panel_id',suffixes=('_a','_b'))
  if not {'tf_dry'}.issubset(q.panel_id):continue
  if len(q)<2:continue
  q['gap']=q.upper_use_a-q.upper_use_b
  baseline=float(q.loc[q.panel_id=='tf_dry','gap'].iloc[0])
  for _,row in q[q.panel_id!='tf_dry'].iterrows():
   dyads.append(dict(min_n=cut,canopy=sp1,understory=sp2,habitat=row.panel_id,gap_tf=baseline,gap_flooded=row.gap,change=row.gap-baseline,wing_diff=row.v42_a-row.v42_b))
pd.DataFrame(res).to_csv(p/'amana_association.csv',index=False)
pd.DataFrame(dyads).to_csv(p/'amana_dyad_gaps.csv',index=False)
print(pd.DataFrame(res).query('core and rho==0.02').to_string(index=False))
print(pd.DataFrame(dyads).query('min_n==5').to_string(index=False))
print(bounds.query('threshold_m==10').to_string(index=False))

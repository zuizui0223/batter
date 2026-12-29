from pathlib import Path
import pandas as pd,numpy as np,itertools
P=Path(__file__).resolve().parent; I=P/'inputs'; O=P/'outputs'
def save(x,n):x.to_csv(O/n,index=False)
# exact-name trait overlap and paired environment using same shared trait-known taxa
L=pd.read_csv(I/'jinan_incidence.csv.gz');C=pd.read_csv(I/'canfly_species.csv');B=pd.read_csv(I/'leptraits_species.csv.gz')
C['value']=C.habitat.eq('Aquatic').astype(float)
B['value']=B.CanopyAffinity.map({'Closed canopy':1.,'Closed canopy (+edge)':1.,'Mixed canopy (closed affinity)':1.,'Open canopy':0.,'Mixed canopy (open affinity)':0.})
out=[];pairs=[]
for endpoint,T,order in [('aquatic_diptera',C,'Diptera'),('closed_butterfly',B,'Lepidoptera')]:
 for cut,strict,agreement in itertools.product([1,10,25],[False,True] if order=='Diptera' else [False],[False,True]):
  t=T[T.value.notna()].copy()
  if strict:t=t[t.traitAssignmentLevelHabitat.eq('Species')]
  a=L[L.order.eq(order)&L.prey.notna()&L.reads.ge(cut)].copy()
  a=a.merge(t[['prey','order','value']],on=['prey','order'])
  d=a[a.kind.eq('diet')]; e=a[a.kind.eq('env')]
  if agreement:e=e[e.prey.eq(e.alternate_prey)&e.order.eq(e.alternate_order)&e.family.eq(e.alternate_family)]
  common=sorted(set(d.prey)&set(e.prey));d=d[d.prey.isin(common)];e=e[e.prey.isin(common)]
  def prof(g):
   z=g[['sample','prey','value']].drop_duplicates(); vals=z.groupby('sample').value.mean();return len(vals),z.prey.nunique(),vals.mean()
  pooled=prof(e.assign(sample=e.group+'|'+e['sample']))
  env={k:prof(v) for k,v in e.groupby('group')}
  for (period,group),g in d.groupby(['period','group']):
   n,m,v=prof(g)
   if n<3 or m<2 or not np.isfinite(v):continue
   for eg,(en,em,ev) in {'pooled':pooled,**env}.items():
    if en>=3 and em>=2:out.append([endpoint,cut,strict,agreement,period,group,eg,n,m,en,em,v,ev,v-ev])
  for period,g in d.groupby('period'):
   q={k:prof(v) for k,v in g.groupby('group')};q={k:v for k,v in q.items() if v[0]>=3 and v[1]>=2}
   for (k,x),(kk,y) in itertools.combinations(q.items(),2):
    pairs.append([endpoint,cut,strict,agreement,period,k,kk,x[0],y[0],x[1],y[1],x[2],y[2],abs(x[2]-y[2])])
save(pd.DataFrame(out,columns=['endpoint','min_reads','species_assignment_only','taxonomy_agreement','period','group','environment','diet_samples','diet_taxa','trap_samples','trap_taxa','diet_trait_fraction','trap_trait_fraction','difference']),'jinan_functional_resource_contrasts.csv')
save(pd.DataFrame(pairs,columns=['endpoint','min_reads','species_assignment_only','taxonomy_agreement','period','group_a','group_b','samples_a','samples_b','taxa_a','taxa_b','value_a','value_b','absolute_gap']),'jinan_functional_pairs.csv')
# Matched-sample two-block regression: nominal partial correlations on identical specimens;
# stricter taxon coverage as primary sensitivity. No within-genus permutation because few taxa.
a=pd.read_csv(O/'named_prey_profiles.csv')
def corr(x,y,c):
 X=np.column_stack([np.ones(len(x)),c]);x=x-X@np.linalg.lstsq(X,x,rcond=None)[0];y=y-X@np.linalg.lstsq(X,y,rcond=None)[0];return np.corrcoef(x,y)[0,1] if np.std(x)>1e-9 and np.std(y)>1e-9 else np.nan
out=[]
for (endpoint,rest),g in a[a.endpoint.eq('diptera_aquatic')].groupby(['endpoint','restriction']):
 for m,cover,wing,ac in itertools.product([3,5],[0,.15,.25],['log_aspect_ratio','log_wing_loading_N_m2','log_digit3_over_digit5'],['log_peak_frequency_khz','log_call_bandwidth_khz']):
  z=g[g.matched.ge(m)&g.coverage.ge(cover)].dropna(subset=['value','log_mass_g',wing,ac,'genus'])
  if len(z)<7:continue
  c=z.log_mass_g.to_numpy();x=z[ac].to_numpy();w=z[wing].to_numpy();y=z.value.to_numpy()
  if len(np.unique(y))<=1:continue
  ar=corr(x,y,np.c_[c,w]);wr=corr(w,y,np.c_[c,x]);d=[]
  for ge in z.genus.unique():
   s=z.genus.ne(ge).to_numpy()
   if sum(s)>=6:d.append((corr(x[s],y[s],np.c_[c[s],w[s]]),corr(w[s],y[s],np.c_[c[s],x[s]])))
  r=np.array(d)
  out.append([rest,m,cover,ac,wing,len(z),z.genus.nunique(),ar,wr,np.nanmin(r[:,0]) if len(r) else np.nan,np.nanmax(r[:,0]) if len(r) else np.nan,np.nanmin(r[:,1]) if len(r) else np.nan,np.nanmax(r[:,1]) if len(r) else np.nan])
save(pd.DataFrame(out,columns=['restriction','min_prey','min_coverage','acoustic','wing','bats','genera','partial_acoustic','partial_wing','acoustic_delete_min','acoustic_delete_max','wing_delete_min','wing_delete_max']),'matched_acoustic_wing.csv')

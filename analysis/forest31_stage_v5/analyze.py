from pathlib import Path
import pandas as pd,numpy as np,itertools
from scipy.spatial.distance import jensenshannon
from scipy.stats import spearmanr
P=Path(__file__).resolve().parent; R=P.parents[1]; I=P/'inputs'; O=P/'outputs'; O.mkdir(exist_ok=True); rng=np.random.default_rng(20261229)
def save(x,n):x.to_csv(O/n,index=False,compression={'method':'gzip','mtime':0} if n.endswith('.gz') else None)
def js(x,y):return jensenshannon(x,y,base=2)
def norm(x):return x/x.sum(axis=-1,keepdims=True)
l=pd.read_csv(I/'jinan_incidence.csv.gz'); sam=pd.read_csv(I/'jinan_samples.csv'); D=l[l.kind.eq('diet')]; E=l[l.kind.eq('env')]; 
# All source rows/read thresholds specified, estimate incidence, not abundance.
def panel(k,threshold,rank):
 d=D[D.reads.ge(threshold)].copy();e=E[E.reads.ge(threshold)].copy()
 if k=='concordant':e=e[e[{'order':'alternate_order','family':'alternate_family','prey':'alternate_prey'}[rank]].eq(e[rank])&e[rank].notna()]
 d=d[d[rank].notna()];e=e[e[rank].notna()]
 if rank=='prey':d=d[d['rank'].eq('Species')];e=e[e['rank'].eq('Species')]
 # retain same full sample roster, remove rows without positive matched taxa only at analysis
 union=sorted(set(d[rank])|set(e[rank]));common=sorted(set(d[rank])&set(e[rank]))
 def mat(z,kind):
  z=z[['period','group','sample',rank]].drop_duplicates()
  a=z.assign(v=1).pivot_table(index=['period','group','sample'],columns=rank,values='v',fill_value=0)
  a=a.reindex(columns=union,fill_value=0)
  a=a[a.sum(axis=1)>0];return a
 return mat(d,'diet'),mat(e,'env'),common
out=[];pairs=[];res=[];groupout=[]
for k,th,rank in itertools.product(['displayed','concordant'],[1,10,25],['order','family','prey']):
 a,b,c=panel(k,th,rank); 
 if len(c)<2:continue
 for period,g in a.groupby(level='period'):
  un=g.to_numpy();mask=g.columns.isin(c); cc=g.loc[:,c];valid=cc.sum(axis=1)>0;g=cc[valid]; x=norm(g.to_numpy().astype(float)); lab=g.index.get_level_values('group').to_numpy();labs=sorted(set(lab));
  if len(labs)!=5 or min((lab==v).sum() for v in labs)<3:continue
  idx=[np.where(lab==v)[0] for v in labs]
  cent=np.stack([x[i].mean(axis=0) for i in idx]); # sample-equal within groups
  pdist=lambda z:np.mean([js(z[i],z[j]) for i,j in itertools.combinations(range(len(z)),2)])
  obs=pdist(cent); null=[]
  # only primary + important sensitivity, exact same 499 draws used across panels
  for _ in range(499):
   xp=x[rng.permutation(len(x))];null.append(pdist(np.stack([xp[i].mean(axis=0) for i in idx])))
  pv=(1+sum(v>=obs for v in null))/500
  out.append([k,th,rank,period,len(g),len(c),un[:,mask].sum()/un.sum(),obs,np.mean(null),pv])
  for i,j in itertools.combinations(range(len(labs)),2):pairs.append([k,th,rank,period,labs[i],labs[j],js(cent[i],cent[j])])
  # unknown trap period coding: pooled primary and every trap group separately
  for env,z in [('pooled',b)]+[(str(gg),v) for gg,v in b.groupby(level='group')]:
   z=z[c];z=z[z.sum(axis=1)>0];v=norm(z.to_numpy().astype(float)).mean(axis=0)
   for j,grp in enumerate(labs):
    res.append([k,th,rank,period,grp,env,len(idx[j]),len(z),js(cent[j],v)])
    if k=='displayed' and th==10 and rank=='family':
     for t,dd,ee in zip(c,cent[j],v):groupout.append([period,grp,env,t,dd,ee,dd-ee])
save(pd.DataFrame(out,columns=['taxonomy','min_reads','rank','period','diet_samples','shared_taxa','shared_diet_incidence_fraction','mean_pair_JS_distance','null_mean','p_one_sided']),'jinan_group_separation.csv')
save(pd.DataFrame(pairs,columns=['taxonomy','min_reads','rank','period','group_a','group_b','distance']),'jinan_group_pairs.csv')
save(pd.DataFrame(res,columns=['taxonomy','min_reads','rank','period','group','environment','diet_samples','trap_samples','distance']),'jinan_environment_distances.csv')
save(pd.DataFrame(groupout,columns=['period','group','environment','family','diet_share','trap_share','difference']),'jinan_family_contrasts.csv.gz')
# independently assigned prey traits: each species profile is a documented diet-union, NOT consumption frequency.
L=pd.read_csv(I/'named_diet_links.csv.gz');C=pd.read_csv(I/'canfly_species.csv');B=pd.read_csv(I/'leptraits_species.csv.gz')
C['aquatic']=C.habitat.eq('Aquatic').astype(float);C['water_assoc']=C.habitat.isin(['Aquatic','SemiAquatic']).astype(float)
B['closed']=B.CanopyAffinity.map({'Closed canopy':1.,'Closed canopy (+edge)':1.,'Mixed canopy (closed affinity)':1.,'Open canopy':0.,'Mixed canopy (open affinity)':0.})
T=pd.read_csv(I/'bat_traits.csv.gz').rename(columns={'accepted_key':'bat'});T['genus']=T.bat.str.split('_').str[0]
for col in ['mass_g','peak_frequency_khz','call_bandwidth_khz','aspect_ratio','wing_loading_N_m2','digit3_over_digit5']:
 T['log_'+col]=np.log(T[col].where(T[col].gt(0)))
Pset=[];units=[];coverage=[];links=[]
for name,t,col,order in [('diptera_aquatic',C,'aquatic','Diptera'),('diptera_water_assoc',C,'water_assoc','Diptera'),('butterfly_closed',B,'closed','Lepidoptera'),('butterfly_wing_cm',B,'wing_cm_mid','Lepidoptera')]:
 for restriction in (['all','species_assignment'] if order=='Diptera' else ['all']):
  tt=t.copy()
  if restriction=='species_assignment':tt=tt[tt.traitAssignmentLevelHabitat.eq('Species')]
  a=L[L.order.eq(order)].merge(tt[tt[col].notna()][['prey','order',col]],on=['prey','order'],how='inner')
  for ba,g in a.groupby('bat'):
   total=L[(L.bat.eq(ba))&L.order.eq(order)].prey.nunique();v=g.drop_duplicates('prey')
   Pset.append([name,restriction,ba,len(v),total,len(v)/total,v[col].mean(),g.unit.nunique()])
  for (u,ba),g in a.groupby(['unit','bat']):
   v=g.drop_duplicates('prey');total=L[(L.bat.eq(ba))&L.unit.eq(u)&L.order.eq(order)].prey.nunique()
   units.append([name,restriction,u,ba,len(v),total,v[col].mean()])
  a=a[['unit','bat','prey','order',col]].rename(columns={col:'value'});a['endpoint']=name;a['restriction']=restriction;links.append(a)
  coverage.append([name,restriction,len(a),a.prey.nunique(),a.bat.nunique(),a.unit.nunique()])
A=pd.DataFrame(Pset,columns=['endpoint','restriction','bat','matched','total_order_prey','coverage','value','units']).merge(T,on='bat',how='left');save(A,'named_prey_profiles.csv')
U=pd.DataFrame(units,columns=['endpoint','restriction','unit','bat','matched','total_order_prey','value']);save(U,'named_study_profiles.csv')
save(pd.concat(links),'matched_prey_links.csv');save(pd.DataFrame(coverage,columns=['endpoint','restriction','links','prey','bats','units']),'trait_coverage.csv')
# Residualize on a single fixed body-mass control first, compare blocks on common complete cases when possible.
def slope(x,y,c):
 X=np.column_stack([np.ones(len(x)),c]);xx=x-X@np.linalg.lstsq(X,x,rcond=None)[0];yy=y-X@np.linalg.lstsq(X,y,rcond=None)[0]
 return np.corrcoef(xx,yy)[0,1] if np.std(xx)>1e-9 and np.std(yy)>1e-9 else np.nan
reg=[];gen=[]
features=['log_peak_frequency_khz','log_call_bandwidth_khz','log_aspect_ratio','log_wing_loading_N_m2','log_digit3_over_digit5']
for (e,s),g in A.groupby(['endpoint','restriction']):
 for minimum in [2,3,5]:
  for f in features:
   z=g[g.matched.ge(minimum)].dropna(subset=['value','log_mass_g',f,'genus'])
   if len(z)<6 or z.genus.nunique()<3:continue
   x,y,c=z[f].to_numpy(),z.value.to_numpy(),z.log_mass_g.to_numpy();r=slope(x,y,c)
   null=[slope(x,y[rng.permutation(len(y))],c) for i in range(999)] if np.isfinite(r) else []
   p=(1+np.sum(np.abs(null)>=abs(r)))/1000 if len(null) else np.nan
   ds=[slope(x[z.genus.ne(ge)],y[z.genus.ne(ge)],c[z.genus.ne(ge)]) for ge in z.genus.unique() if z.genus.ne(ge).sum()>=5];ds=[d for d in ds if np.isfinite(d)]
   reg.append([e,s,minimum,f,len(z),z.genus.nunique(),r,p,min(ds,default=np.nan),max(ds,default=np.nan)])
   if minimum==3:gen.extend([[e,s,f,ba] for ba in z.bat])
save(pd.DataFrame(reg,columns=['endpoint','restriction','min_prey','trait','bats','genera','partial_r_mass','naive_perm_p','leave_genus_min','leave_genus_max']),'trait_associations.csv')
save(pd.DataFrame(gen,columns=['endpoint','restriction','trait','bat']),'trait_association_membership.csv')
# Actual registered forest observation comparison (acoustic and capture kept separate).
Z=pd.read_csv(I/'forest_rows.csv.gz');forests=set(Z.landscape_id)
Z=Z[Z.tier.eq('A')&Z.primary_representation.eq(1)&Z.n_layers.eq(2)&Z.effort.gt(0)&Z['count'].notna()&Z.landscape_id.isin(forests)&Z.layer.isin(['lower','upper'])&Z.accepted_key.notna()].copy()
Z['value']=Z['count']/Z.effort
q=Z.pivot_table(index=['landscape_id','method','accepted_key'],columns='layer',values=['value','count'],aggfunc='sum').dropna().reset_index();q.columns=['forest','method','bat']+[a+'_'+b for a,b in q.columns[3:]];q=q[q.count_lower+q.count_upper>=5];q['upper_share']=q.value_upper/(q.value_upper+q.value_lower);save(q,'forest_observed_two_layer.csv')
V=[];scores=[]
for (e,s),g in A.groupby(['endpoint','restriction']):
 for m in [2,3,5]:
  z=q.merge(g[g.matched.ge(m)][['bat','value','matched','coverage','genus','log_mass_g']+features],on='bat');z=z[z.groupby(['forest','method']).bat.transform('size').ge(2)].copy()
  for method,d in z.groupby('method'):
   for col in ['value','upper_share']:d[col+'_center']=d[col]-d.groupby('forest')[col].transform('mean')
   V.append(d.assign(endpoint=e,restriction=s,min_prey=m))
   # Equal forest weighted centered slope and signed pair fractions, use repeated species labels coherently.
   def stat(a,col='value'):
    u=a[col]-a.groupby('forest')[col].transform('mean');v=a.upper_share-a.groupby('forest').upper_share.transform('mean');w=1/a.groupby('forest').bat.transform('size')
    return (w*u*v).sum()/(w*u*u).sum() if (w*u*u).sum()>1e-12 else np.nan
   obs=stat(d);sp=d[['bat','value']].drop_duplicates().set_index('bat').value;null=[]
   if len(sp)>=4 and np.isfinite(obs):
    for _ in range(499):
     a=d.copy();a['value']=a.bat.map(dict(zip(sp.index,rng.permutation(sp.values))));null.append(stat(a))
   pp=(1+sum(abs(i)>=abs(obs) for i in null))/(1+len(null)) if null else np.nan
   pr=[]
   for f,v in d.groupby('forest'):
    for i,j in itertools.combinations(range(len(v)),2):
     x=v.iloc[i];y=v.iloc[j];a=(x.value-y.value)*(x.upper_share-y.upper_share)
     if a!=0:pr.append(np.sign(a))
   scores.append([e,s,m,method,len(d),d.bat.nunique(),d.forest.nunique(),obs,pp,len(pr),np.mean(np.array(pr)>0) if pr else np.nan])
if V:save(pd.concat(V),'forest_profile_matches.csv')
save(pd.DataFrame(scores,columns=['endpoint','restriction','min_prey','method','bat_forest_records','bats','forests','centered_slope','species_perm_p','n_nontied_pairs','concordance']),'forest_profile_associations.csv')
print('complete')

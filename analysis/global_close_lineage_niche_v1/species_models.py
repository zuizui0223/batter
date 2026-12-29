from common import *
models=[];coef=[];members=[];deletions=[];coverage=[]
def outcome(q,domain,panel=None):
 if domain=='climate_center':return z(q[CL]),CL
 if domain=='climate_width':return z(q[CW]),CW
 if domain=='coarse_diet':return np.sqrt(q[D]/100).to_numpy(),D
 if domain=='coded_space':return q[['open_vs_clutter']].to_numpy(),['open_vs_clutter']
 if domain=='food':return P[panel].loc[q.index].to_numpy(),P[panel].columns
 if domain=='resource':return q[['resource']].to_numpy(),['resource']
 raise ValueError(domain)
def run(q,g,domain,panel,adjust,method,size='mass',strict=True,permutation=False):
 q=groups(q,g)
 meta=cohort_summary(q);meta.update(groups=q[g].nunique())
 if len(q)<12 or meta['groups']<5:return dict(meta,status='insufficient_overlap'),None,None
 Y,names=outcome(q,domain,panel)
 base=[size]+(CL if adjust in ('climate','climate_food') else [])+(FPC if adjust in ('food','climate_food') else [])
 Z=np.column_stack([pd.get_dummies(q[g],dtype=float),z(q[base])])
 X=z(q[T]);L=None
 if method=='PGLS0.9':
  L=cholesky(ksub(q.index,.9)+1e-10*np.eye(len(q)),lower=True)
  Z=solve_triangular(L,Z,lower=True);Y=solve_triangular(L,Y,lower=True);X=solve_triangular(L,X,lower=True)
 ans,B=fit(Z,X,Y,min_df=8,cluster=q.genus.values,perm=permutation and method=='FE')
 return dict(meta,**ans),B,names
def collect(q,g,domain,panel,adjust,method,scenario,guild='all',size='mass',detail=False):
 mm=dict(panel=panel or 'atlas',domain=domain,adjust=adjust,group=g,method=method,scenario=scenario,guild=guild,size=size)
 q=groups(q,g)
 if guild!='all':q=q[q.guild.eq(guild)]
 r,B,names=run(q,g,domain,panel,adjust,method,size,permutation=detail)
 models.append(dict(mm,**r))
 if detail:
  for bat in q.index:members.append(dict(mm,bat=bat,group_key=q.loc[bat,g],family=q.loc[bat,'family'],genus=q.loc[bat,'genus'],guild_value=q.loc[bat,'guild'],realm=q.loc[bat,'realm']))
 if B is not None:
  for i,t in enumerate(T):
   for j,c in enumerate(names):coef.append(dict(mm,trait=t,response=c,beta=B[i,j],species=r['species']))
 if detail and r['status']=='ok':
  for col in ['genus','family']:
   for val in q[col].unique():
    qq=q[q[col].ne(val)]
    rr,bb,nn=run(qq,g,domain,panel,adjust,method,size)
    if bb is not None and r['status']=='ok':
     deletions.append(dict(mm,drop=col,omitted=val,**rr,**{f'beta_{t}_{c}':bb[i,j] for i,t in enumerate(T) for j,c in enumerate(nn) if domain!='food' and domain!='coarse_diet'}))
# full atlas: paired-trait overlap and same exact groups; same-genus primary, family cohort broader.
for name,q in [('atlas_strict',Q),('exact_diet_mixed',COMMON)]:
 for gg in (['gg','fg'] if name=='atlas_strict' else ['gg_exact']):
  for guild in (['all','invertebrate','fruit'] if name=='atlas_strict' else ['all']):
   for method in ['FE','PGLS0.9']:
    for dom in ['climate_center','climate_width','coarse_diet']:
     collect(q,gg,dom,None,'none',method,name,guild,detail=name=='atlas_strict' and gg=='gg')
# climate sensitivity within mostly matching broad diet, same exact realm or guild, known foraging mode and source basis
for name,q,g,size in [('exact_diet',Q,'gg_exact','mass'),('same_realm',Q[Q.realm.notna()],'gg_realm','mass'),('reviewed_mode',Q[Q.foraging_group.notna()],'gg_mode','mass'),('measured_peak',Q[Q.peak_frequency_khz_basis.eq('median of measured sources')],'gg','mass'),('forearm',Q.dropna(subset=['forearm']),'gg','forearm'),('strict_climate30',Q[Q.climate_cells.ge(30)],'gg','mass')]:
 for guild in ['all','invertebrate','fruit']:
  for method in ['FE','PGLS0.9']:
   for dom in ['climate_center','climate_width']:collect(q,g,dom,None,'none',method,name,guild,size)
# Fine food: composition is not constrained by matching on the response.
for p,ph in P.items():
 guild=TYPE[p];q=Q[Q.guild.eq(guild)].join(PCs[p],how='inner')
 for g in ['gg','fg']:
  for meth in ['FE','PGLS0.9']:
   for dom,ad in [('climate_center','none'),('climate_width','none'),('food','none'),('climate_center','food'),('climate_width','food'),('food','climate')]:
    collect(q,g,dom,p,ad,meth,'fine',guild,detail=g=='gg' and p in ['batbase_arthropod_order','batbase_arthropod_prey_family','fricke_positive_plant_family'] and ad!='none')
 # Paired exact broad diet / source provenance where data permit
 for name,qs,g,size in [('fine_exact_diet',q,'gg_exact','mass'),('fine_measured_peak',q[q.peak_frequency_khz_basis.eq('median of measured sources')],'gg','mass'),('fine_forearm',q.dropna(subset=['forearm']),'gg','forearm')]:
  for dom,ad in [('climate_center','food'),('food','climate')]:collect(qs,g,dom,p,ad,'FE',name,guild,size)
# actual food-resource axis models individually; keep metric source separate, both climate and food-resource response on exact cohort.
rr=pd.read_csv(RES/'outputs/species_resource_profiles.csv.gz').query("gate=='primary'")
re=pd.read_csv(EXT/'outputs/plant_profiles.csv').query("gate=='primary'")
resources=[]
for (ds,metric),g in rr.groupby(['dataset','metric']):
 if metric not in ['tree_or_palm','log_fruit_width_mm','log_length_mm']:continue
 resources.append((ds+':'+metric,'invertebrate' if g.domain.iloc[0]=='arthropod' else 'fruit',g.set_index('bat')['mean']))
for (ds,ch,metric),g in re.groupby(['dataset','channel','metric']):
 if metric!='tree':continue
 resources.append((ds+':'+ch+':'+metric,'fruit' if ch=='fruit' else 'nectar',g.set_index('bat')['mean']))
for p,guild,y in resources:
 q=Q[Q.guild.eq(guild)].join(y.rename('resource'),how='inner')
 for g in ['gg','fg']:
  for meth in ['FE','PGLS0.9']:
   for dom,ad in [('resource','climate'),('climate_center','none')]:collect(q,g,dom,p,ad,meth,'resource',guild)
# coded space, separate from observed height; condition on food PCs
H=pd.read_csv(EXT/'outputs/afrobat_domains.csv')
print('Afrobat cols',H.columns.tolist())
h=pd.read_csv(EXT/'outputs/extended_resource_matrix.csv.gz').set_index('accepted_key')
q=Q[Q.guild.eq('invertebrate')].join(h[['open_vs_clutter']],how='inner').dropna(subset=['open_vs_clutter'])
for p in ['afrobat_all_positive','afrobat_typical_only',None]:
 a=q.join(PCs[p],how='inner') if p else q
 for g in ['gg','fg']:
  b=groups(a,g)
  coverage.append(dict(panel=p or 'coded_only',group=g,**cohort_summary(b),groups=b[g].nunique(),mixed_groups=b.groupby(g).open_vs_clutter.nunique().gt(1).sum(),open=b.open_vs_clutter.eq(1).sum(),clutter=b.open_vs_clutter.eq(0).sum()))
  for me in ['FE','PGLS0.9']:
   collect(a,g,'coded_space',p,'climate_food' if p else 'climate',me,'coded_space','invertebrate')
# save
pd.DataFrame(models).to_csv(OUT/'species_models.csv.gz',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(coef).to_csv(OUT/'species_coefficients.csv.gz',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(members).to_csv(OUT/'species_memberships.csv.gz',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(deletions).to_csv(OUT/'species_deletions.csv.gz',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(coverage).to_csv(OUT/'coded_space_support.csv',index=False)
R=pd.DataFrame(models)
print(R.query("status=='ok' and ((scenario=='atlas_strict' and group=='gg') or (scenario=='fine' and group=='gg' and adjust!='none'))")[['panel','domain','adjust','guild','method','species','groups','df','partial_all','adjusted_all','partial_DIII','partial_DV','partial_peak','vif_max']].to_string(index=False))
print('Completed',len(R),'species models; gates',R.status.value_counts().to_dict())

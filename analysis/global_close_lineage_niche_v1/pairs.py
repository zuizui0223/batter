from common import *
models=[];coef=[];members=[];coverage=[]
def run(q,ed,lab,dom,adjust,method,scen,guild,size='mass'):
 meta=dict(panel=lab or 'atlas',domain=dom,adjust=adjust,method=method,scenario=scen,guild=guild,size=size,pairs=len(ed),species=len(set(ed.a)|set(ed.b)),genera=ed.genus.nunique(),families=ed.family.nunique(),median_tree_dist=ed.tree_dist.median(),median_coarse_dist=ed.coarse_dist.median(),median_food_dist=ed.fine_dist.median())
 if len(ed)<9 or ed.genus.nunique()<5:
  models.append(dict(meta,status='insufficient_pairs'));return
 q=q.loc[sorted(set(ed.a)|set(ed.b))]
 # Same biological contrast for all domains, global scaling applied to paired species before differencing.
 ia=q.index.get_indexer(ed.a);ib=q.index.get_indexer(ed.b)
 C=np.zeros((len(ed),len(q)));C[np.arange(len(ed)),ia]=1;C[np.arange(len(ed)),ib]=-1
 base=[size]+(CL if adjust in ('climate','climate_food') else [])+(FPC if adjust in ('food','climate_food') else [])
 Z=C@z(q[base]);X=C@z(q[T])
 if dom=='climate_center':Y=C@z(q[CL]);names=CL
 elif dom=='climate_width':Y=C@z(q[CW]);names=CW
 elif dom=='coarse_diet':Y=C@np.sqrt(q[D]/100).to_numpy();names=D
 else:Y=C@P[lab].loc[q.index].to_numpy();names=P[lab].columns
 if method=='PGLS0.9':
  V=C@ksub(q.index,.9)@C.T
  L=cholesky(V+1e-10*np.eye(len(ed)),lower=True)
  Z=solve_triangular(L,Z,lower=True);Y=solve_triangular(L,Y,lower=True);X=solve_triangular(L,X,lower=True)
 ans,B=fit(Z,X,Y,min_df=5)
 models.append(dict(meta,**ans))
 if B is not None:
  for i,t in enumerate(T):
   for j,k in enumerate(names):coef.append(dict(meta,trait=t,response=k,beta=B[i,j]))
def collect(q,scen,guild='all',lab=None,coarse=None,fine_max=None,realm=False,one=False,size='mass',group='gg'):
 if guild!='all':q=q[q.guild.eq(guild)]
 p=P[lab] if lab else None
 e=match_pairs(q,g=group,fine=p,max_food=fine_max,coarse_max=coarse,shared_realm=realm,one=one)
 coverage.append(dict(scenario=scen,guild=guild,panel=lab or 'atlas',eligible_species=len(q),eligible_genera=q.genus.nunique(),pairs=len(e),paired_species=len(e)*2,genera=e.genus.nunique(),families=e.family.nunique(),median_tree_dist=e.tree_dist.median(),median_food_dist=e.fine_dist.median(),median_coarse_dist=e.coarse_dist.median()))
 if len(e):members.extend(e.assign(scenario=scen,subset_guild=guild,panel=lab or 'atlas').to_dict('records'))
 for method in ['OLS','PGLS0.9']:
  for dom in ['climate_center','climate_width']:
   run(q,e,lab,dom,'none',method,scen,guild,size)
   if lab and fine_max is None:run(q,e,lab,dom,'food',method,scen,guild,size)
  # no circular fine food outcome after conditioning on fine food similarity.
  if lab and fine_max is None:
   for adj in ['none','climate']:run(q,e,lab,'food',adj,method,scen,guild,size)
  if not lab and coarse is None and group!='gg_exact':run(q,e,lab,'coarse_diet','none',method,scen,guild,size)
for guild in ['all','invertebrate','fruit']:
 for label,opts in [('nearest',{}),('one_genus',{'one':True}),('near_identical_coarse',{'coarse':.10}),('same_realm',{'realm':True}),('measured_peak',{}),('forearm',{'size':'forearm'}),('same_mode',{'group':'gg_mode'})]:
  q=Q
  if label=='measured_peak':q=q[q.peak_frequency_khz_basis.eq('median of measured sources')]
  if label=='forearm':q=q.dropna(subset=['forearm'])
  if label=='same_mode':q=q[q.foraging_group.notna()]
  collect(q,label,guild,**opts)
for p in P:
 a=Q[Q.guild.eq(TYPE[p])].join(PCs[p],how='inner')
 for name,opts in [('fine_nearest',{}),('fine_one_genus',{'one':True}),('fine_similar35',{'fine_max':.35}),('fine_similar25',{'fine_max':.25}),('fine_same_realm',{'realm':True}),('fine_near_identical_coarse',{'coarse':.1})]:
  collect(a,name,TYPE[p],p,**opts)
R=pd.DataFrame(models)
for n,o in [('pair_models',R),('pair_coefficients',pd.DataFrame(coef)),('pair_memberships',pd.DataFrame(members))]:
 o.to_csv(OUT/(n+'.csv.gz'),index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(coverage).to_csv(OUT/'pair_coverage.csv',index=False)
print(R.query("status=='ok' and scenario in ['nearest','one_genus','near_identical_coarse','fine_nearest','fine_similar35','fine_similar25']")[['panel','scenario','guild','domain','adjust','method','pairs','genera','df','partial_all','adjusted_all','partial_DIII','partial_DV','partial_peak','vif_max']].to_string(index=False))
print('Completed',len(R),R.status.value_counts().to_dict())

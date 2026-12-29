from common import *
models=[];membership=[];deletes=[];pmodels=[];pmeta=[];pmembers=[];three=[]
def get_local(q,method,th,group='gg'):
 h=VP[(VP.method==method)&(VP.n>=th)].merge(q,left_on='bat',right_index=True,validate='many_to_one')
 h['local_group']=h.unit+'|'+h[group]
 h=h[h.groupby('local_group').bat.transform('nunique')>=2].copy()
 assert not h.duplicated(['unit','bat']).any()
 return h
def within(h,base):
 # equal landscape, then local matched group, then species rows.
 group=h.local_group;hc=h.groupby(group).bat.transform('size')
 gc=h[['landscape_id','local_group']].drop_duplicates().groupby('landscape_id').size()
 w=np.sqrt(1/hc.to_numpy()/h.landscape_id.map(gc).to_numpy()/h.landscape_id.nunique())
 uniq=h.drop_duplicates('bat').set_index('bat').sort_index()
 # scale species-level variables by the exact unique species, not replicated detections
 def tx(cols):
  a=pd.DataFrame(z(uniq[cols]),index=uniq.index,columns=cols).loc[h.bat].reset_index(drop=True)
  return (a-a.groupby(group.to_numpy()).transform('mean')).to_numpy()*w[:,None]
 y=h.upper_share-h.groupby(group).upper_share.transform('mean')
 # effective independent species contrast rank regardless of repeated panels
 A=pd.get_dummies(h.bat,dtype=float)
 A=(A-A.groupby(group.to_numpy()).transform('mean')).to_numpy()
 effective=int(np.linalg.matrix_rank(A))
 return tx(base),tx(T),y.to_numpy()[:,None]*w[:,None],effective,uniq
def fit_local(h,adjust,size='mass'):
 n=h.bat.nunique();g=h.genus.nunique()
 meta=dict(rows=len(h),species=n,genera=g,families=h.family.nunique(),forests=h.landscape_id.nunique(),units=h.unit.nunique(),groups=h.local_group.nunique(),insect=h[h.guild.eq('invertebrate')].bat.nunique(),fruit=h[h.guild.eq('fruit')].bat.nunique(),unequal_effort_rows=int(h.effort_unequal.sum()))
 if n<9 or g<5 or meta['forests']<3:return dict(meta,status='insufficient_overlap')
 base=[size]+(CL if adjust in ['climate','climate_food'] else [])+(FPC if adjust in ['food','climate_food'] else [])
 Z,X,Y,eff,un=within(h,base)
 # weights already normalized; through-origin after fixed effects
 r,B=fit(Z,X,Y,eff_n=eff,min_df=5)
 return dict(meta,contrast_rank=eff,**r)
def collect(q,method,th,group,lab,adj,scenario,guild='all',size='mass',detail=False):
 if guild!='all':q=q[q.guild.eq(guild)]
 h=get_local(q,method,th,group)
 meta=dict(panel=lab or 'atlas',method=method,threshold=th,group=group,adjust=adj,scenario=scenario,guild=guild,size=size)
 r=fit_local(h,adj,size);models.append(dict(meta,**r))
 if detail:
  for _,row in h.iterrows():membership.append(dict(meta,bat=row.bat,genus=row.genus,family=row.family,guild_value=row.guild,forest=row.landscape_id,unit=row.unit,local_group=row.local_group,n=row.n,upper_share=row.upper_share,effort_lower=row.effort_lower,effort_upper=row.effort_upper))
 if r['status']=='ok' and detail:
  for col in ['genus','family','landscape_id']:
   for val in h[col].unique():
    b=h[h[col].ne(val)].copy()
    b=b[b.groupby('local_group').bat.transform('nunique')>=2]
    rr=fit_local(b,adj,size);deletes.append(dict(meta,drop=col,omitted=val,**rr))
 # same three-axis coverage: realized height support, exact unique species with known fine food.
 if lab is not None and detail and adj=='climate_food':
  three.append(dict(meta,**r))
 return h
# local groups: primary strict genus+guild, family+guild benchmark; same method and actual panels.
for me in ['capture','acoustic']:
 for th in [5,10]:
  for group in ['gg','fg']:
   for guild in ['all','invertebrate','fruit']:
    for adj in ['mass','climate']:
     collect(Q,me,th,group,None,adj,'primary',guild,detail=group=='gg')
  # more exact diet and alternative trait-provenance/size control
  for scen,g,q,size in [('exact_diet','gg_exact',COMMON,'mass'),('measured_peak','gg',Q[Q.peak_frequency_khz_basis.eq('median of measured sources')],'mass'),('same_mode','gg_mode',Q[Q.foraging_group.notna()],'mass'),('forearm','gg',Q.dropna(subset=['forearm']),'forearm')]:
   collect(q,me,th,g,None,'mass',scen,size=size,detail=False)
  for lab,p in P.items():
   q=Q[Q.guild.eq(TYPE[lab])].join(PCs[lab],how='inner')
   for g in ['gg','fg']:
    for adj in ['mass','climate','food','climate_food']:
     collect(q,me,th,g,lab,adj,'fine',TYPE[lab],detail=g=='gg')
# Direct height difference from same panel, then pair averaged across forests.
def local_dyads(h):
 rows=[]
 for lg,g in h.groupby('local_group'):
  gu=g.set_index('bat')
  for a,b in itertools.combinations(sorted(gu.index),2):
   rows.append((a,b,g.landscape_id.iloc[0],g.unit.iloc[0],gu.loc[a,'upper_share']-gu.loc[b,'upper_share']))
 g=pd.DataFrame(rows,columns=['a','b','forest','unit','delta_upper'])
 if g.empty:return pd.DataFrame(columns=['a','b','delta_upper','forests','units'])
 # repeated source panels within forest equal; repeated forests equal.
 u=g.groupby(['a','b','forest']).delta_upper.mean().reset_index()
 z=u.groupby(['a','b']).agg(delta_upper=('delta_upper','mean'),forests=('forest','nunique')).join(g.groupby(['a','b']).unit.nunique().rename('units'))
 return z.reset_index()
def pcollect(q,me,th,lab,group,scen,max_food=None,one=False,coarse=None):
 g=get_local(q,me,th,group);dy=local_dyads(g)
 p=match_pairs(q,g=group,fine=P[lab] if lab else None,max_food=max_food,one=one,coarse_max=coarse,eligible=set(zip(dy.a,dy.b)))
 p=p.merge(dy,on=['a','b'],how='inner',validate='one_to_one')
 meta=dict(panel=lab or 'atlas',method=me,threshold=th,group=group,scenario=scen,pairs=len(p),species=len(set(p.a)|set(p.b)),genera=p.genus.nunique(),families=p.family.nunique(),forest_pair_occurrences=p.forests.sum(),median_food_dist=p.fine_dist.median())
 pmeta.append(meta)
 pmembers.extend(p.assign(panel=meta['panel'],method=me,threshold=th,scenario=scen).to_dict('records'))
 for adj in ['mass','climate']+(['climate_food'] if lab and max_food is None else []):
  rec=dict(meta,adjust=adj)
  if len(p)<9 or p.genus.nunique()<5:pmodels.append(dict(rec,status='insufficient_pairs'));continue
  u=q.loc[sorted(set(p.a)|set(p.b))]
  cols=['mass']+(CL if adj!='mass' else [])+(FPC if adj=='climate_food' else [])
  ia=u.index.get_indexer(p.a);ib=u.index.get_indexer(p.b)
  C=np.zeros((len(p),len(u)));C[np.arange(len(p)),ia]=1;C[np.arange(len(p)),ib]=-1
  Y=p.delta_upper.to_numpy()[:,None];X=C@z(u[T]);Z=C@z(u[cols])
  for method in ['OLS','PGLS0.9']:
   if method=='PGLS0.9':
    L=cholesky(C@ksub(u.index,.9)@C.T+1e-10*np.eye(len(p)),lower=True)
    X=solve_triangular(L,X,lower=True);Z=solve_triangular(L,Z,lower=True);Y=solve_triangular(L,Y,lower=True)
   r,B=fit(Z,X,Y,min_df=5);pmodels.append(dict(rec,phylo=method,**r))
for me in ['capture','acoustic']:
 for th in [5,10]:
  for name,opts in [('nearest',{}),('one_genus',{'one':True}),('near_identical_coarse',{'coarse':.1})]:pcollect(Q,me,th,None,'gg',name,**opts)
  for lab,p in P.items():
   q=Q[Q.guild.eq(TYPE[lab])].join(PCs[lab],how='inner')
   for name,opts in [('fine_nearest',{}),('fine_similar35',{'max_food':.35}),('fine_similar25',{'max_food':.25})]:pcollect(q,me,th,lab,'gg',name,**opts)
for n,a in [('vertical_models',models),('vertical_memberships',membership),('vertical_deletions',deletes),('vertical_pairs',pmodels),('vertical_pair_memberships',pmembers)]:
 pd.DataFrame(a).to_csv(OUT/(n+'.csv.gz'),index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(pmeta).to_csv(OUT/'vertical_pair_coverage.csv',index=False)
pd.DataFrame(three).to_csv(OUT/'three_axis_support.csv',index=False)
R=pd.DataFrame(models)
print(R.query("method=='acoustic' and threshold==5 and group=='gg' and scenario=='primary'").to_string(index=False))
print(R.query("method=='capture' and threshold==5 and group=='gg' and scenario=='primary'").to_string(index=False))
print(R.query("status=='ok' and group=='gg' and scenario=='fine'").to_string(index=False))
print('Completed',len(R),R.status.value_counts().to_dict())

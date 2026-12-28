"""Skeleton versus whole-wing geometry: recurrent same-guild canopy spacing."""
from pathlib import Path
src=Path(__file__).resolve().parent.parent/'within_guild_phylo_niche_v1/run.py'
exec(compile(src.read_text().split("for (lab,m),h0 in sets.items():")[0],str(src),'exec'))
G=['fruit','aerial','animal_glean','nectar','omnivore','flutter','trawl','blood']
for h in [a,d]:h['block']=h.block+'|'+h.family
a=a[a.guild.isin(G)];d=d[d.guild.isin(G)&d.method.isin(['capture','acoustic'])]
V=read('trait_values');B0=read('trait_basis')
eligible_geom={'median of measured sources','value used in the synthesis'}
Z=pd.DataFrame(index=T.index);scales=[];audit=[]
for c,raw in [('ar','aspect_ratio'),('wl','wing_loading_N_m2'),('fa','forearm_mm')]:
 v=T[raw].where(T[raw]>0)
 z=V[V.trait.eq(raw)&V.estimated.eq(0)&V.value.gt(0)]
 if c!='fa':
  basis=B0[B0.trait.eq(raw)].set_index('accepted_key').basis;v=v.where(basis.isin(eligible_geom)&v.index.isin(z.accepted_key))
 else:basis=B0[B0.trait.eq(raw)].set_index('accepted_key').basis
 s=np.log(v);mu=s.mean();sd=s.std();Z[c]=(s-mu)/sd;scales.append(dict(trait=c,mean_log=mu,sd_log=sd,n=s.notna().sum()))
 for k,x in v.dropna().items():
  audit.append(dict(key=k,trait=c,value=x,basis=basis.get(k,''),nonestimated_records=int(z.accepted_key.eq(k).sum())))
pd.DataFrame(scales).to_csv(O/'wing_scales.csv',index=False);pd.DataFrame(audit).to_csv(O/'wing_provenance.csv',index=False)
scale2=pd.DataFrame(scales).set_index('trait')
# Paired source sensitivity: same published study note and specimen with LSA convention.
q=V[V.trait.isin(['aspect_ratio','wing_loading_N_m2'])&V.estimated.eq(0)&V.value.gt(0)&V.source.str.contains('Crane et al. wing review',na=False)&V.note.str.contains('area LSA',na=False)].copy()
q['specimen']=q.specimen.fillna('summary');q['log_value']=np.log(q.value)
q=q.pivot_table(index=['accepted_key','source','note','specimen'],columns='trait',values='log_value',aggfunc='mean').dropna(subset=['aspect_ratio','wing_loading_N_m2']).reset_index()
q.to_csv(O/'crane_paired_source_rows.csv',index=False)
alt=q.groupby(['accepted_key','source','note'])[['aspect_ratio','wing_loading_N_m2']].mean().groupby('accepted_key').mean().rename(columns={'aspect_ratio':'ar','wing_loading_N_m2':'wl'})
for c in ['ar','wl']:Z[c+'_crane']=(alt[c]-scale2.loc[c,'mean_log'])/scale2.loc[c,'sd_log']
env=pd.concat([pd.read_csv(R/'analysis/gedi_layer_gap_v1/environment.csv'),pd.read_csv(R/'analysis/acoustic_gedi_expansion_v1/environment_new.csv')],ignore_index=True);es=pd.read_csv(R/'analysis/gedi_layer_gap_v1/environment_scale.csv',index_col=0)
metrics=['upper30','upper','lower','pgap','trough'];env[metrics]=(env[metrics]-es.loc[metrics,'mean'])/es.loc[metrics,'sd']
assert not env[['forest','support']].duplicated().any()
def merge_env(h,support='primary',exclude=()):
 e=env[env.eligible&env.support.eq(support)].set_index('forest')
 return h[~h.forest.isin(exclude)].join(e[metrics],on='forest',how='inner').reset_index(drop=True)
food=pd.read_csv(R/'analysis/congeneric_diet_niche_v1/pairs.csv.gz');food_pairs=set(food.loc[food.same_food,'pair'])
F=['finger','ar','wl','mass','peak','band'];allcols=F+['fa','ar_crane','wl_crane']
def pairify(h):
 q=h.join(Z,on='key').dropna(subset=['finger','mass','peak','band','family','guild']);rows=[]
 for block,g in q.groupby('block'):
  assert not g.key.duplicated().any()
  for x,y in itertools.combinations(g.sort_values('key').itertuples(),2):
   hi,lo=(x,y) if x.finger>=y.finger else (y,x);p=x.key+'|'+y.key
   v=dict(method=x.method,forest=x.forest,block=block,guild=x.guild,family=x.family,pair=p,a=x.key,b=y.key,n=min(x.n,y.n),signed_gap=hi.center-lo.center,absolute_gap=abs(hi.center-lo.center),congeneric=x.genus==y.genus,shared_food=p in food_pairs)
   for c in allcols:
    k=getattr(hi,c)-getattr(lo,c);v[c+'_signed']=k;v[c+'_abs']=abs(k)
   if hasattr(x,'width'):v['width_gap']=abs(x.width-y.width)
   rows.append(v)
 return pd.DataFrame(rows)
pairs=pairify(a);pairs.to_csv(O/'pairs.csv',index=False)
parent=R/'analysis/component_gap_gedi_v1/run.py';s=parent.read_text();exec(compile(s[s.index('def prune('):s.index('def solve(')],str(parent),'exec'))
coverage=[];effects=[];diag=[];nested=[];deletions=[]
def stat(h,m,g,scope,y,sample,envs,kind='abs',cols=F,primary=False,detail=False):
 h=h.copy();terms=[]
 for e in envs:
  for c in cols:
   k=c+'_'+kind+'@'+e;h[k]=h[c+'_'+kind]*h[e];terms.append(k)
 q=prune(h,terms,y);nf=q.forest.nunique();sp=sorted(set(q.a)|set(q.b));nu=q.pair.nunique()
 row=dict(method=m,guild=g,scope=scope,outcome=y,sample=sample,env='+'.join(envs),kind=kind,model='+'.join(cols),primary=primary,raw_rows=len(h),rows=len(q),forests=nf,species=len(sp),pairs=nu,blocks=q.block.nunique(),fit=False,complete_deletions=False);coverage.append(row)
 if nf<3 or len(sp)<10 or nu<10:return
 def fit(z):
  d0=design(z,terms,y)
  if d0 is None:return None
  X,Y=d0;b=np.linalg.lstsq(X,Y,rcond=None)[0];v=b.tolist();names=terms.copy()
  if detail:v.extend([b[0]-b[1],b[0]-b[2]]);names.extend(['finger_minus_ar','finger_minus_wl'])
  return np.array(v),names,d0
 def components(X,Y):
  ss=Y@Y;loss={}
  for name,j in [('controls',[3,4,5]),('bone',[0,3,4,5]),('geometry',[1,2,3,4,5]),('full',list(range(6)))]+[('drop_'+c,[j for j in range(6) if j!=i]) for i,c in enumerate(F)]:
   W=X[:,j];b=np.linalg.lstsq(W,Y,rcond=None)[0];loss[name]=np.sum((Y-W@b)**2)
  return dict(within_R2_full=1-loss['full']/ss,within_R2_bone=1-loss['bone']/ss,within_R2_geometry=1-loss['geometry']/ss,within_R2_controls=1-loss['controls']/ss,partial_R2_bone=(loss['geometry']-loss['full'])/loss['geometry'],partial_R2_geometry=(loss['bone']-loss['full'])/loss['bone'],**{f'partial_R2_{c}':(loss['drop_'+c]-loss['full'])/loss['drop_'+c] for c in F})
 v=fit(q)
 if v is None:return
 b,names,(X,Y)=v;row['fit']=True;before=len(diag);nb=len(nested)
 ss=Y@Y;sse=np.sum((Y-X@b[:len(terms)])**2)
 if detail:
  z=X/np.linalg.norm(X,axis=0);corr=z.T@z;vif=np.diag(np.linalg.inv(corr));diag.append(dict(**row,condition=np.linalg.cond(z),**{f'vif_{c}':u for c,u in zip(cols,vif)},corr_finger_AR=corr[0,1],corr_finger_WL=corr[0,2],corr_AR_WL=corr[1,2]))
  nested.append(dict(**row,**components(X,Y)))
 ses=[];ranges=[]
 for axis,keys in [('forest',q.forest.unique()),('species',sp),('pair',q.pair.unique())]:
  vv=[]
  for k in keys:
   r=q[(q.a!=k)&(q.b!=k)] if axis=='species' else q[q[axis]!=k]
   z=prune(r,terms,y);v=fit(z)
   if v is not None:
    vv.append(v[0])
    if detail:deletions.append(dict(method=m,guild=g,sample=sample,delete=axis,id=k,**components(*v[2])))
  if len(vv)==len(keys) and len(vv)>=3:
   z=np.array(vv);ses.append(np.sqrt((len(z)-1)/len(z)*((z-z.mean(0))**2).sum(0)));ranges.append([z.min(0),z.max(0)])
  else:ses.append(np.full(len(b),np.nan));ranges.append([np.full(len(b),np.nan)]*2)
 row['complete_deletions']=bool(np.isfinite(ses).all());se=np.maximum.reduce(ses);df=min(nf,len(sp),nu)-1
 for rec in diag[before:]+nested[nb:]:rec['complete_deletions']=row['complete_deletions']
 for i,k in enumerate(names):
  ci=t.ppf(.975,df)*se[i];p=2*t.sf(abs(b[i]/se[i]),df) if se[i]>0 and np.isfinite(se[i]) else np.nan
  effects.append(dict(**row,term=k,term_type='joint' if i<len(terms) else 'contrast',beta=b[i],lo=b[i]-ci,hi=b[i]+ci,p=p,forest_delete_min=ranges[0][0][i],forest_delete_max=ranges[0][1][i],species_delete_min=ranges[1][0][i],species_delete_max=ranges[1][1][i],pair_delete_min=ranges[2][0][i],pair_delete_max=ranges[2][1][i],within_R2=1-sse/ss))
for m in ['capture','acoustic']:
 focal='fruit' if m=='capture' else 'aerial';h0=pairs[pairs.method==m]
 for g in ['pooled']+G:
  h=h0 if g=='pooled' else h0[h0.guild==g];z=merge_env(h)
  stat(z,m,g,'family','absolute_gap','primary',['upper30'],primary=g==focal,detail=g in ['pooled',focal])
  if g not in ['pooled',focal]:continue
  # Reconstruct matched complete cohort before nested reduced fits.
  q=prune(z,[c+'_abs' for c in F]+['upper30'],'absolute_gap')
  stat(z,m,g,'family','absolute_gap','ratio_full_cohort',['upper30'],cols=['finger','mass','peak','band'])
  stat(q,m,g,'family','absolute_gap','ratio_matched',['upper30'],cols=['finger','mass','peak','band'])
  stat(q,m,g,'family','absolute_gap','geometry_matched',['upper30'],cols=['ar','wl','mass','peak','band'])
  for y in ['signed_gap','absolute_gap']:stat(z,m,g,'family',y,'primary',['upper30'],'signed')
  stat(z,m,g,'family','absolute_gap','forearm_adjusted',['upper30'],cols=F+['fa'])
  for lab,support,ex,n,ee in [('n20','primary',(),20,['upper30']),('no_BDFFP','primary',('BDFFP',),10,['upper30']),('reference_only','primary',('Nouragues','Redwood_CA'),10,['upper30']),('upper20','primary',(),10,['upper']),('near20','near',(),10,['upper']),('lower_adjusted','primary',(),10,['upper30','lower']),('pgap','primary',(),10,['pgap']),('trough','primary',(),10,['trough'])]:
   stat(merge_env(h[h.n>=n],support,ex),m,g,'family','absolute_gap',lab,ee)
  for scope,w in [('genus',h[h.congeneric]),('shared_food',h[h.shared_food])]:stat(merge_env(w),m,g,scope,'absolute_gap','primary',['upper30'])
  # matched primary canonical/Crane paired-study support
  zz=z.dropna(subset=['ar_abs','wl_abs','ar_crane_abs','wl_crane_abs'])
  stat(zz,m,g,'family','absolute_gap','crane_matched_canonical',['upper30'])
  stat(zz,m,g,'family','absolute_gap','crane_matched_paired',['upper30'],cols=['finger','ar_crane','wl_crane','mass','peak','band'])
  for lab,w in [('native_effort',d[d.basis.isin(known)]),('native_all',d)]:
   w=pairify(w);w=w[w.method==m];w=w if g=='pooled' else w[w.guild==g]
   for y in ['absolute_gap','width_gap']:stat(merge_env(w),m,g,'family',y,lab,['upper30'])
 print(m,'complete',flush=True)
C=pd.DataFrame(coverage);E=pd.DataFrame(effects);E['p_holm']=np.nan
sel=E.primary&E.term.isin([c+'_abs@upper30' for c in F[:3]])&E.p.notna();p=E.loc[sel,'p'].sort_values()
if len(p):E.loc[p.index,'p_holm']=np.minimum(1,np.maximum.accumulate(p.to_numpy()*np.arange(6,6-len(p),-1)))
C.to_csv(O/'coverage.csv',index=False);E.to_csv(O/'effects.csv',index=False);pd.DataFrame(diag).to_csv(O/'collinearity.csv',index=False);pd.DataFrame(nested).to_csv(O/'nested_models.csv',index=False);pd.DataFrame(deletions).to_csv(O/'block_deletions.csv',index=False)
print(C[C.primary].to_string(index=False));print(E[E.primary][['term','beta','lo','hi','p','p_holm']].to_string(index=False))

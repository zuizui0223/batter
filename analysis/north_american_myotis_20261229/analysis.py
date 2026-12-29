from pathlib import Path
import re, json, hashlib, math, gzip
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar, minimize
from scipy.special import logsumexp
from scipy.linalg import cho_factor, cho_solve
from scipy.stats import norm

from itertools import combinations
ROOT=Path(__file__).parent
I=ROOT/'inputs'; O=ROOT/'outputs'; O.mkdir(exist_ok=True)
pages=(I/'miller_allen_1928.txt').read_text().split('\f')
rows=[]; rejects=[]
for g in pd.read_csv(ROOT/'specimen_groups.tsv',sep='\t').itertuples():
 for catalog in g.catalog_ids.split():
  match=[l for l in pages[g.page-1].splitlines() if re.search(r'(?<!\d)'+catalog+r'(?!\d)',l)]
  if len(match)!=1:
   rejects.append((g.page,catalog,'nonunique line'));continue
  line=match[0]; tail=re.split(r'(?<!\d)'+catalog+r'(?!\d)',line,maxsplit=1)[1]
  tail=re.sub(r'(\d)[,.]\s+(\d)(?!\d)',r'\1.\2',tail)
  tail=re.sub(r'(\d),(\d)',r'\1.\2',tail)
  v=[float(x) for x in re.findall(r'\d+\.\d+',tail)]
  # first columns = head/body, tail, ear, tragus, forearm, thumb, MC3, MC5.
  if len(v)<8 or not(30<=v[4]<=50 and 4<=v[5]<=10 and 25<=v[6]<=45 and 25<=v[7]<=45):
   rejects.append((g.page,catalog,'unreadable/shifted columns'));continue
  rows.append((g.species,g.region,g.historical_taxon,catalog,g.page-17,g.page,v[4],v[6],v[7],line.strip()))
d=pd.DataFrame(rows,columns=['species','region','historical_taxon','catalog_id','printed_page','pdf_page','forearm_mm','mc3_mm','mc5_mm','source_line'])
assert d.catalog_id.is_unique
d.to_csv(O/'historical_metacarpals.csv',index=False)
pd.DataFrame(rejects,columns=['pdf_page','catalog_id','reason']).to_csv(O/'historical_rejected.csv',index=False)
totals=[('Myotis evotis',111,61,50,'text example; locality/age not specified'),('Myotis volans',137,66,51,'Menlo Park, California; specimen; age not specified'),('Myotis sodalis',131,69.5,46.5,'text example; locality/age not specified'),('Myotis yumanensis',63,56,44.5,'text example; locality/age not specified'),('Myotis velifer',87,72,57.5,'text example; locality/age not specified'),('Myotis californicus',150,58,46,'text example; locality/age not specified'),('Myotis lucifugus',39,60,48,'text example; historical species concept; locality/age not specified')]
pd.DataFrame(totals,columns=['species','printed_page','digit3_total_mm','digit5_total_mm','qualification']).assign(pdf_page=lambda x:x.printed_page+17,primary_db_eligible=False,source='Miller & Allen 1928').to_csv(O/'historical_full_digit_candidates.csv',index=False)
# Restrict macroregional analysis to connected region-by-species configurations (at least two co-recorded spp).
# "region" = state/province, not confirmed local sympatry.
results=[]; effects=[]
for label,spp in [('west',['Myotis evotis','Myotis thysanodes','Myotis volans']),('east',['Myotis lucifugus','Myotis septentrionalis','Myotis sodalis'])]:
 a=d[d.species.isin(spp)].copy()
 shared=a.groupby('region').species.nunique();a=a[a.region.isin(shared[shared>=2].index)].copy()
 a['logfa']=np.log(a.forearm_mm)-np.log(a.forearm_mm).mean()
 S=pd.get_dummies(a.species,drop_first=True,dtype=float); R=pd.get_dummies(a.region,drop_first=True,dtype=float)
 X=np.column_stack([np.ones(len(a)),a.logfa,S,R]); names=['intercept','log_forearm']+S.columns.tolist()+R.columns.tolist()
 Z=pd.get_dummies(a.species+'|'+a.region,dtype=float).to_numpy(); ZZ=Z@Z.T
 n,p=X.shape
 assert np.linalg.matrix_rank(X)==p
 for target in ['mc3_mm','mc5_mm','log_mc3_minus_log_mc5']:
  y=np.log(a.mc3_mm.to_numpy())-np.log(a.mc5_mm.to_numpy()) if target.startswith('log_') else np.log(a[target].to_numpy())
  def calc(logr,full=False):
   ratio=np.exp(logr); V=np.eye(n)+ratio*ZZ
   ch=cho_factor(V); viX=cho_solve(ch,X); viy=cho_solve(ch,y)
   xt=X.T@viX; beta=np.linalg.solve(xt,X.T@viy)
   res=y-X@beta; rss=res@cho_solve(ch,res); sig=rss/(n-p)
   obj=(n-p)*np.log(sig)+2*np.log(np.diag(ch[0])).sum()+np.linalg.slogdet(xt)[1]
   return (obj,beta,sig,np.linalg.inv(xt)*sig,ratio) if full else obj
  opt=minimize_scalar(calc,bounds=(-16,10),method='bounded');_,b,sig,cov,ratio=calc(opt.x,True)
  results.append(dict(panel=label,trait=target,n_specimens=n,n_species=a.species.nunique(),n_regions=a.region.nunique(),n_species_region=a.groupby(['species','region']).ngroups,sd_individual_log=float(np.sqrt(sig)),sd_species_region_log=float(np.sqrt(sig*ratio)),icc=float(ratio/(1+ratio)),allometry=float(b[1]),reml_success=bool(opt.success)))
  species=sorted(a.species.unique())
  for s1,s2 in combinations(species,2):
   contrast=np.zeros(p)
   if s2 in names:contrast[names.index(s2)]=1
   if s1 in names:contrast[names.index(s1)]-=1
   est=contrast@b; se=np.sqrt(contrast@cov@contrast)
   effects.append(dict(panel=label,trait=target,species_a=s1,species_b=s2,percent_difference=100*np.expm1(est),ci_low=100*np.expm1(est-1.96*se),ci_high=100*np.expm1(est+1.96*se)))
pd.DataFrame(results).to_csv(O/'morphology_reml.csv',index=False)
pd.DataFrame(effects).to_csv(O/'morphology_species_contrasts.csv',index=False)
# Humboldt appendix nightly records (one acoustic site switches height across seasons;
# contemporaneous fixed-height stations are controls, not independent height replicates).
ac=[]; bad=[]; count_species=['Myotis californicus','Myotis yumanensis','Myotis evotis','Myotis volans','Myotis lucifugus','Lasiurus blossevillii','Antrozous pallidus','Eptesicus fuscus','Lasionycteris noctivagans','Lasiurus cinereus','Myotis thysanodes','Tadarida brasiliensis','Corynorhinus townsendii','unknown']
for pg,p in enumerate((I/'humboldt_2018.txt').read_text().split('\f'),1):
 m=re.search(r'Appendix B Table (\d+)\. Summary of acoustic bat data',p)
 if not m: continue
 table=int(m[1])
 for line in p.splitlines():
  m=re.match(r'^\s*(\d{1,2}/\d{1,2}/18)\s+([YN])\s+(.*)',line)
  if not m:continue
  vals=m[3].split()
  if len(vals)<15 or not all(x.isdigit() for x in vals[:15]) or sum(map(int,vals[:14]))!=int(vals[14]):
   bad.append((table,pg,line.strip()));continue
  date=pd.to_datetime(m[1],format='%m/%d/%y')
  for s,num in zip(count_species,vals[:14]):
   if s.startswith('Myotis '):ac.append((table,pg,date,m[2]=='Y',s,int(num)))
a=pd.DataFrame(ac,columns=['appendix_table','pdf_page','date','operational','species','passes'])
assert not a.duplicated(['appendix_table','date','species']).any()
a.to_csv(O/'humboldt_nightly_myotis.csv',index=False)
pd.DataFrame(bad,columns=['appendix_table','pdf_page','source_line']).to_csv(O/'humboldt_row_rejects.csv',index=False)
# Limit to reported tower effort periods and dates with operational tower.
a=a[a.operational & (a.date>=pd.Timestamp('2018-08-21')) & (a.date<=pd.Timestamp('2018-10-28'))].copy()
a['post']=a.date>=pd.Timestamp('2018-09-09')
a['tower']=a.appendix_table.isin([9,10])
a=a[~a.tower | ((a.appendix_table==9)&a.post) | ((a.appendix_table==10)&~a.post)]
a=a[a.date.isin(a[a.tower].date)]
a['station']=np.where(a.tower,'tower',a.appendix_table.astype(str))
# exact same dates for each station and tower; each retained control in both periods with >=5 operational nights.
table=a.groupby(['station','post']).date.nunique().unstack(fill_value=0)
keep=table[(table.get(False,0)>=5)&(table.get(True,0)>=5)].index
a=a[a.station.isin(keep)]
a.to_csv(O/'humboldt_common_date_panel.csv',index=False)
# Poisson FE with species-specific model: station + date effects, tower x post.
# Robust date-cluster SE controls correlation across stations and avoids treating passes as bats.
rr=[]
for s,g in a.groupby('species'):
 X=pd.concat([pd.get_dummies(g.station,drop_first=True,dtype=float),(g.tower&g.post).astype(float).rename('tower_post')],axis=1)
 # nonzero count check in 4 design cells; otherwise don't estimate
 cells=g.groupby(['tower','post']).passes.sum()
 if len(cells)!=4 or (cells==0).any():
  rr.append(dict(species=s,status='zero cell',n_station_nights=len(g),tower_pre=int(cells.get((True,False),0)),tower_post=int(cells.get((True,True),0)),control_pre=int(cells.get((False,False),0)),control_post=int(cells.get((False,True),0))));continue
 try:
  # Profile out date fixed effects exactly: multinomial conditional likelihood per date.
  xx=X.to_numpy(); yy=g.passes.to_numpy(); date=g.date.to_numpy()
  groups=[np.where(date==t)[0] for t in np.unique(date)]
  def calc(b,full=False):
   ll=0.; score=np.zeros(len(b)); H=np.zeros((len(b),len(b))); meat=H.copy()
   for idx in groups:
    z=xx[idx]; counts=yy[idx]; N=counts.sum()
    if N==0:continue
    eta=z@b; logden=logsumexp(eta); p=np.exp(eta-logden)
    ll+=counts@eta-N*logden
    u=z.T@(counts-N*p);score+=u
    H+=N*((z.T*p)@z-np.outer(p@z,p@z))
    meat+=np.outer(u,u)
   if full:return H,meat
   return -ll,-score
  fit=minimize(calc,np.zeros(xx.shape[1]),jac=True,method='BFGS',options={'gtol':1e-6})
  if np.linalg.norm(fit.jac)>1e-3 or np.max(np.abs(fit.x))>20:raise ValueError('conditional Poisson unstable')
  H,meat=calc(fit.x,True); inv=np.linalg.inv(H); cov=inv@meat@inv*(len(groups)/(len(groups)-1))
  b=fit.x[-1]; se=np.sqrt(cov[-1,-1])
  rr.append(dict(species=s,status='exploratory',n_station_nights=len(g),n_dates=g.date.nunique(),n_stations=g.station.nunique(),tower_pre=int(cells.loc[True,False]),tower_post=int(cells.loc[True,True]),control_pre=int(cells.loc[False,False]),control_post=int(cells.loc[False,True]),log_rate_did=b,se=se,rate_ratio=np.exp(b),ci_low=np.exp(b-1.96*se),ci_high=np.exp(b+1.96*se)))
 except Exception as ex: rr.append(dict(species=s,status=str(ex)))
rr=pd.DataFrame(rr);rr.to_csv(O/'humboldt_did.csv',index=False)
# random-effects partial pooling across identifiable species (exploratory species-specific tower changes)
q=rr[(rr.status=='exploratory') & np.isfinite(rr.se)&(rr.se>0)].copy()
if len(q)>1:
 y=q.log_rate_did.to_numpy(); v=q.se.to_numpy()**2
 def f(tau2):
  w=1/(v+tau2); mu=sum(w*y)/sum(w);return np.log(v+tau2).sum()+np.log(w.sum())+sum(w*(y-mu)**2)
 opt=minimize_scalar(f,bounds=(0,25),method='bounded');tau2=opt.x; w=1/(v+tau2);mu=sum(w*y)/sum(w)
 q['pooled_log_rate']=mu+tau2/(tau2+v)*(y-mu); q['pooled_rate_ratio']=np.exp(q.pooled_log_rate)
 q['between_species_sd_log']=np.sqrt(tau2);q.to_csv(O/'humboldt_partial_pooling.csv',index=False)
# Sensitivity including zero-count cells. Conditional date FE and species x station
# intercepts, common hypermean and exchangeable species slopes. Fixed SD grid;
# regularized MAP, not a causal height estimate or free heterogeneity estimate.
species=sorted(a.species.unique()); stations=sorted(a.station.unique()); K=len(species); J=len(stations)
blocks=[]
for k,s in enumerate(species):
 g=a[a.species==s]
 for date,h in g.groupby('date'):
  if h.passes.sum()==0:continue
  xx=np.zeros((len(h),1+K*J))
  for i,row in enumerate(h.itertuples()):
   j=stations.index(row.station)
   if j>0:xx[i,1+k*J+j-1]=1
   if row.tower and row.post:xx[i,1+k*J+J-1]=1
  blocks.append((xx,h.passes.to_numpy()))
out=[]
for tau in [1.,2.,4.]:
 def obj(b):
  loss=.5*(b[0]/5)**2; grad=np.zeros_like(b);grad[0]=b[0]/25
  for k in range(K):
   ids=slice(1+k*J,1+k*J+J-1); i=1+k*J+J-1
   loss+=.5*np.sum((b[ids]/3)**2)+.5*((b[i]-b[0])/tau)**2
   grad[ids]+=b[ids]/9; dd=(b[i]-b[0])/tau**2;grad[i]+=dd;grad[0]-=dd
  for x,y in blocks:
   z=x@b; l=logsumexp(z); n=y.sum(); loss+=n*l-y@z; grad+=x.T@(n*np.exp(z-l)-y)
  return loss,grad
 fit=minimize(obj,np.zeros(1+K*J),jac=True,method='L-BFGS-B',options={'maxiter':1000,'ftol':1e-12,'gtol':1e-7})
 for k,s in enumerate(species):
  b=fit.x[1+k*J+J-1]
  out.append(dict(species=s,assumed_between_species_sd=tau,common_mean_log_rate=fit.x[0],map_log_rate_ratio=b,map_rate_ratio=np.exp(b),converged=bool(fit.success),gradient_max=np.max(np.abs(fit.jac))))
pd.DataFrame(out).to_csv(O/'humboldt_hierarchical_prior_sensitivity.csv',index=False)
# Illinois table 2 published percentages, integers inferred, not effort-standardized.
il=pd.DataFrame([(1985,35,40,37,17,6,0),(1986,25,28,56,4,12,0),(1987,21,38,38,10,10,4),(1988,22,36,55,9,0,0)],columns=['year','n','pct_lt2','pct_2_4','pct_4_6','pct_6_8','pct_gt8'])
for c in il.columns[2:]:il[c.replace('pct_','inferred_n_')]=np.round(il[c]*il.n/100).astype(int)
assert (il.filter(like='inferred_n_').sum(axis=1)==il.n).all()
il.to_csv(O/'illinois_sodalis_table2.csv',index=False)
# Indiana source test statistics, not reconstructing raw observations.
pd.DataFrame([('alone', 'three species',.03,2,86,'>0.9'),('same_site_same_night','lucifugus vs sodalis',45.23,1,38,'<0.001'),('same_site','lucifugus vs septentrionalis',.47,1,52,'>0.4'),('same_site','septentrionalis vs sodalis',.02,1,13,'>0.9')],columns=['context','contrast','F','df1','df2','p_reported']).to_csv(O/'indiana_reported_tests.csv',index=False)
# Approximate means/SE read from figure 3 pixels (not raw capture heights).
pd.DataFrame([
 ('alone','none','Myotis lucifugus',2.8,.2),('alone','none','Myotis septentrionalis',2.9,1.0),('alone','none','Myotis sodalis',2.9,.4),
 ('paired','lucifugus-septentrionalis','Myotis lucifugus',3.4,.3),('paired','lucifugus-septentrionalis','Myotis septentrionalis',3.8,.6),
 ('paired','lucifugus-sodalis','Myotis lucifugus',2.2,.2),('paired','lucifugus-sodalis','Myotis sodalis',5.3,.5),
 ('paired','septentrionalis-sodalis','Myotis septentrionalis',3.2,.9),('paired','septentrionalis-sodalis','Myotis sodalis',3.3,.5)
],columns=['context','pair','species','approx_mean_m','approx_se_m']).assign(source='Lee & McCracken 2004 Fig. 3; digitized to 0.1 m; not effort corrected').to_csv(O/'indiana_digitized_means.csv',index=False)
summary={'specimens':len(d),'species':d.species.nunique(),'regions':d.region.nunique(),'species_region':int(d.groupby(['species','region']).ngroups),'rejected_specimens':len(rejects),'full_digit_candidates':len(totals),'humboldt_all_rows':len(ac),'humboldt_all_station_nights':len(ac)//6,'humboldt_rejected_rows':len(bad),'common_date_panel_station_nights':int(len(a)/6),'common_dates':int(a.date.nunique()),'common_stations':int(a.station.nunique()),'humboldt_passes_common_panel':int(a.passes.sum()),'new_historical_full_digit_candidates':6,'target_species':9,'prior_missing_full_digits':8,'operational_station_nights':int(sum(1 for x in ac if x[3])/6),'formal_joint_primary_species':0,'new_primary_digit_records':0,'formal_joint_full_digit_vertical_model':'blocked: no primary-qualified region matched total digits and effort-adjusted independent vertical replicates'}
(O/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
for stem in ['humboldt_nightly_myotis','humboldt_common_date_panel']:
 (O/(stem+'.csv.gz')).write_bytes(gzip.compress((O/(stem+'.csv')).read_bytes(),mtime=0))
print(json.dumps(summary,indent=2)); print(pd.DataFrame(results).to_string(index=False));print(rr.to_string(index=False))

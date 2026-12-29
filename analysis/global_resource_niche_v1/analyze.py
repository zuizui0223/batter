import pandas as pd,numpy as np,itertools
from pathlib import Path
BASE=Path('../global_functional_niche_atlas_v1') if Path('../global_functional_niche_atlas_v1').exists() else Path('../global_macro')
m=pd.read_csv(BASE/'outputs/global_species_matrix.csv.gz').set_index('accepted_key')
d=pd.read_pickle('inputs/linked.pkl')
metrics={'arthropod':['log_length_mm','order_dispersal_percentile','nocturnal','Habitat_forest','log_mass_mg'],'plant':['log_fruit_width_mm','log_fruit_length_mm','log_seed_width_mm','tree_or_palm']}
def breadth(v):
 v=np.sort(v);n=len(v)
 return np.dot(2*np.arange(n)-n+1,v)*2/(n*(n-1))
def jacc(a,b):return 1-len(a&b)/len(a|b)
rows=[]; pair=[];rep=[]; same_loc=[]
for (ds,dom),g in d.groupby(['dataset','domain']):
 for metric in metrics[dom]:
  for gate,minn,f in [('primary',2,.5),('coverage25',2,.25),('min3',3,.5)]:
   h=g.drop_duplicates(['accepted_key','study','prey']); profiles={}
   for (k,study),q in h.groupby(['accepted_key','study']):
    t=q.dropna(subset=[metric]); n=len(t)
    if n<minn or n/len(q)<f:continue
    mean=t[metric].mean(); br=breadth(t[metric].to_numpy()) if metric.startswith('log_') else np.nan
    rows.append(dict(dataset=ds,domain=dom,metric=metric,gate=gate,bat=k,study=study,n_matched=n,n_exact=len(q),coverage=n/len(q),mean=mean,breadth=br))
    if gate=='primary':profiles[k,study]=(mean,set(t.prey))
   if gate!='primary':continue
   work={}
   for (k,study),(val,labels) in profiles.items():work.setdefault(study,{})[k]=(val,labels)
   def sameguild(k):
    z=m.loc[k];return bool(z.diet_primary and ((z.diet_invertebrate_pct>=70) if dom=='arthropod' else (z.diet_fruit_pct>=70)))
   for study,w in work.items():
    w={k:v for k,v in w.items() if sameguild(k)};work[study]=w
    for a,b in itertools.combinations(sorted(w),2):
     va,aa=w[a];vb,bb=w[b];pair.append(dict(dataset=ds,domain=dom,metric=metric,study=study,a=a,b=b,congeneric=m.loc[a,'genus']==m.loc[b,'genus'],jaccard=jacc(aa,bb),abs_difference=abs(va-vb)))
   # two studies, same pair of bat species, compare self vs crossed alternatives
   for s1,s2 in itertools.combinations(sorted(work),2):
    x,y=work[s1],work[s2]
    for a,b in itertools.combinations(sorted(set(x)&set(y)),2):
     va,aa=x[a];vb,bb=x[b];wa,ca=y[a];wb,cb=y[b]
     self_d=(abs(va-wa)+abs(vb-wb))/2;cross_d=(abs(va-wb)+abs(vb-wa))/2
     self_j=(jacc(aa,ca)+jacc(bb,cb))/2;cross_j=(jacc(aa,cb)+jacc(bb,ca))/2
     rep.append(dict(dataset=ds,domain=dom,metric=metric,s1=s1,s2=s2,a=a,b=b,congeneric=m.loc[a,'genus']==m.loc[b,'genus'],self_diff=self_d,cross_diff=cross_d,delta=cross_d-self_d,self_j=self_j,cross_j=cross_j,delta_j=cross_j-self_j))
   # coordinate-matched comparison; coordinates rounded per #175, not identical period
   h=g[g.site.ne('')].drop_duplicates(['accepted_key','study','site','prey'])
   for (study,site),q in h.groupby(['study','site']):
    w={}
    for k,t in q.groupby('accepted_key'):
     t1=t.dropna(subset=[metric])
     if len(t1)>=minn and len(t1)/len(t)>=f and sameguild(k):w[k]=(t1[metric].mean(),set(t1.prey))
    for a,b in itertools.combinations(sorted(w),2):
     va,aa=w[a];vb,bb=w[b];same_loc.append(dict(dataset=ds,domain=dom,metric=metric,study=study,site=site,a=a,b=b,congeneric=m.loc[a,'genus']==m.loc[b,'genus'],jaccard=jacc(aa,bb),abs_difference=abs(va-vb)))
P=pd.DataFrame(rows);P.to_pickle('inputs/study_profiles.pkl')
Q=pd.DataFrame(pair);S=pd.DataFrame(same_loc);R=pd.DataFrame(rep)
Q.to_pickle('inputs/pairs.pkl');R.to_pickle('inputs/repeated_pairs.pkl')
summ=[]
for typ,q in [('study',Q),('study_coordinate',S)]:
 for (ds,dom,met),g in q.groupby(['dataset','domain','metric']):
  for sub,t in [('all',g),('congeneric',g[g.congeneric])]:
   if t.empty:continue
   z=t.groupby('study')[['jaccard','abs_difference']].mean()
   summ.append(dict(panel=typ,dataset=ds,domain=dom,metric=met,subset=sub,case_pairs=len(t),studies=len(z),species=len(set(t.a)|set(t.b)),mean_jaccard=z.jaccard.mean(),mean_abs_difference=z.abs_difference.mean()))
pd.DataFrame(summ).to_csv('outputs/same_study_pairs.csv',index=False)
r=[]
for (ds,dom,met),g in R.groupby(['dataset','domain','metric']):
 for sub,t in [('all',g),('congeneric',g[g.congeneric])]:
  if t.empty:continue
  z=t.groupby(['s1','s2'])[['self_diff','cross_diff','delta','self_j','cross_j','delta_j']].mean()
  r.append(dict(dataset=ds,domain=dom,metric=met,subset=sub,pair_work_cases=len(t),work_pairs=len(z),species=len(set(t.a)|set(t.b)),**z.mean().to_dict(),fraction_positive=(t.delta>0).mean()))
pd.DataFrame(r).to_csv('outputs/repeated_species_pairs.csv',index=False)
# Species profiles equally weighted by paper; no raw study data committed
A=P.groupby(['dataset','domain','metric','gate','bat']).agg(studies=('study','nunique'),matched_study_species=('n_matched','sum'),exact_study_species=('n_exact','sum'),mean=('mean','mean'),breadth=('breadth','mean')).reset_index();A.to_csv('outputs/species_resource_profiles.csv.gz',index=False,compression={'method':'gzip','mtime':0})
cov=[]
for (ds,dom,met,gate),g in A.groupby(['dataset','domain','metric','gate']):
 for w in [1,2]:
  t=g[g.studies>=w]; x=m.reindex(t.bat)
  cov.append(dict(dataset=ds,domain=dom,metric=met,gate=gate,min_studies=w,bats=len(t),joint_climate_diet=x.complete_climate_diet.sum(),digits=(x.digit3_mm.notna()&x.digit5_mm.notna()).sum(),peak=x.peak_frequency_khz.notna().sum()))
pd.DataFrame(cov).to_csv('outputs/profile_coverage.csv',index=False)
# exact cohorts, fixed effect and phylogenetic sensitivity, standardized response
phy=np.load(BASE/'outputs/phylo_cor.npz');keys={k:i for i,k in enumerate(phy['accepted_key'])};cor=phy['cor']
def z(x):
 x=np.asarray(x,float);s=x.std(axis=0);return (x-x.mean(axis=0))/np.where(s>0,s,1)
def fit(x,y,L=None):
 if L is not None:x=np.linalg.solve(L,x);y=np.linalg.solve(L,y)
 b=np.linalg.lstsq(x,y,rcond=None)[0];rr=y-x@b;return float((rr**2).sum()),np.linalg.matrix_rank(x),b
cl=['bio1_mean','bio4_mean','bio12_mean','bio15_mean']
sets={'digits':['digit3_mm','digit5_mm'],'DIII':['digit3_mm'],'DV':['digit5_mm'],'peak':['peak_frequency_khz'],'wing':['aspect_ratio','wing_loading_N_m2']}
rr=[]
for (ds,dom,met,gate),g in A.groupby(['dataset','domain','metric','gate']):
 for w in [1,2]:
  a=g[g.studies>=w].set_index('bat').join(m,how='inner');a=a[a.complete_climate_diet & ((a.diet_invertebrate_pct>=70) if dom=='arthropod' else (a.diet_fruit_pct>=70))]
  for outcome in ['mean','breadth'] if met.startswith('log_') else ['mean']:
   for ts,t in sets.items():
    b=a.dropna(subset=cl+['mass_g']+t+[outcome]);b=b[(b[['mass_g']+t]>0).all(axis=1)]
    for model in ['family_FE','PGLS_lambda05','PGLS_lambda1']:
     q=b[b.family.map(b.family.value_counts())>=2] if model=='family_FE' else b[b.index.isin(keys)]
     # report all insufficient rows but restrict PGLS to primary gate, else expensive and redundant
     if model!='family_FE' and gate!='primary':continue
     n=len(q);pre=dict(dataset=ds,domain=dom,metric=met,gate=gate,min_studies=w,outcome=outcome,traits=ts,model=model,n=n,families=q.family.nunique())
     if n<20 or q[outcome].std()==0:rr.append(dict(pre,status='insufficient_or_constant'));continue
     X=np.column_stack([np.ones(n),z(np.log(q[['mass_g']]))])
     if model=='family_FE': X=np.column_stack([X,pd.get_dummies(q.family,drop_first=True,dtype=float)])
     C=z(q[cl]);T=z(np.log(q[t]));Y=z(q[outcome])
     L=None
     if model!='family_FE':
      ix=[keys[k] for k in q.index];G=cor[np.ix_(ix,ix)];lam=.5 if model.endswith('05') else 1.
      try:L=np.linalg.cholesky(lam*G+(1-lam)*np.eye(n)+np.eye(n)*1e-8)
      except np.linalg.LinAlgError:rr.append(dict(pre,status='phylo_cholesky_failed'));continue
     e0,r0,_=fit(X,Y,L);ec,rc,_=fit(np.column_stack([X,C]),Y,L);et,rt,_=fit(np.column_stack([X,T]),Y,L);ef,rf,beta=fit(np.column_stack([X,C,T]),Y,L)
     if n-rf<5 or min(e0,ec,et)<=1e-12:rr.append(dict(pre,status='insufficient_df'));continue
     row=dict(pre,status='ok',df=n-rf,climate_partial_R2=1-ec/e0,trait_partial_R2=1-et/e0,trait_given_climate=1-ef/ec,trait_given_climate_adj=1-(ef/(n-rf))/(ec/(n-rc)),climate_given_trait=1-ef/et,climate_given_trait_adj=1-(ef/(n-rf))/(et/(n-rt)),beta1=beta[-len(t)],beta2=beta[-1] if len(t)==2 else np.nan)
     if ts=='digits':
      e3,r3,_=fit(np.column_stack([X,C,T[:,0]]),Y,L);e5,r5,_=fit(np.column_stack([X,C,T[:,1]]),Y,L)
      row.update(DIII_unique=1-ef/e5,DV_unique=1-ef/e3)
     rr.append(row)
B=pd.DataFrame(rr);B.to_csv('outputs/macro_associations.csv.gz',index=False,compression={'method':'gzip','mtime':0})
print('primary coverage:');print(pd.DataFrame(cov).query("gate=='primary' and min_studies==1").to_string(index=False))
print('repeated species, fruit width');print(pd.DataFrame(r).query("metric=='log_fruit_width_mm'").to_string(index=False))
print('macro primary:');print(B.query("gate=='primary' and min_studies==1 and status=='ok' and outcome=='mean'")[['dataset','metric','traits','model','n','trait_given_climate_adj','climate_given_trait_adj','beta1','beta2']].to_string(index=False))

import pandas as pd, numpy as np, re, itertools, json, hashlib, os
from pathlib import Path
from collections import Counter
O=Path('outputs');O.mkdir(exist_ok=True)
BASE=Path('../global_functional_niche_atlas_v1') if Path('../global_functional_niche_atlas_v1').exists() else Path('../global_macro')
M=BASE/'outputs/global_species_matrix.csv.gz'
m=pd.read_csv(M).set_index('accepted_key')
d=pd.read_pickle('inputs/matched.pkl')
orders='Archaeognatha Zygentoma Ephemeroptera Odonata Blattodea Mantodea Orthoptera Phasmatodea Phasmida Dermaptera Plecoptera Embioptera Zoraptera Psocodea Psocoptera Phthiraptera Thysanoptera Hemiptera Homoptera Hymenoptera Coleoptera Strepsiptera Neuroptera Megaloptera Raphidioptera Diptera Mecoptera Siphonaptera Trichoptera Lepidoptera Araneae Opiliones Scorpiones Pseudoscorpiones Solifugae Amblypygi Uropygi Schizomida Ixodida Trombidiformes Sarcoptiformes Mesostigmata Isopoda Decapoda Amphipoda Collembola Diplura Protura Geophilomorpha Scolopendromorpha Lithobiomorpha Scutigeromorpha Julida Spirobolida Spirostreptida Polydesmida'.split()
om={o:o for o in orders};om.update(Phasmida='Phasmatodea',Homoptera='Hemiptera',Psocoptera='Psocodea',Phthiraptera='Psocodea')
def classify(path):
 if not isinstance(path,str):return None,None,None
 p=[x.strip() for x in path.split(' | ')]
 if 'Arthropoda' in p:
  vals=set(om[x] for x in p if x in om); f=set(x for x in p if re.fullmatch('[A-Z][a-z]+idae',x));return 'arthropod', next(iter(vals)) if len(vals)==1 else None,next(iter(f)) if len(f)==1 else None
 if set(p)&{'Plantae','Viridiplantae','Spermatophytes','Magnoliophyta','Angiospermae','Embryophyta','Tracheophyta'}:
  f=set(x for x in p if re.fullmatch('[A-Z][a-z]+aceae',x));return 'plant',None,next(iter(f)) if len(f)==1 else None
 return None,None,None
d[['domain','order','prey_family']]=pd.DataFrame([classify(x) for x in d.target_taxon_path],index=d.index)
def sourcetype(x):
 for s,p in [('batbase','Bat Eco-Interactions'),('pest','Tuneu-Corral'),('frugivore','Fricke,'),('neobat','NeoBat Interactions')]:
  if p in x:return s
 return 'excluded'
d['dataset']=d.source_short.map(sourcetype)
d['study']=d.study_citation.str.strip()
d['site']=np.where(d.latitude.notna()&d.longitude.notna(),d.latitude.round(2).astype(str)+','+d.longitude.round(2).astype(str),'')
d.groupby(['dataset','source_short'],dropna=False).agg(records=('accepted_key','size'),species=('accepted_key','nunique'),works=('study','nunique')).reset_index().to_csv(O/'source_audit.csv',index=False)
d=d[d.dataset.ne('excluded') & d.domain.notna() & d.study.notna() & d.study.ne('')].copy()
d['guild']=d.accepted_key.map(pd.Series(np.where(m.diet_primary & (m.diet_invertebrate_pct>=70),'arthropod',np.where(m.diet_primary & ((m.diet_fruit_pct+m.diet_nectar_pct)>=70),'plant','other')),index=m.index))
d['joint']=d.accepted_key.map(m.complete_climate_diet)
d['digit']=d.accepted_key.map(m.digit3_mm.notna()&m.digit5_mm.notna())
d['peak']=d.accepted_key.map(m.peak_frequency_khz.notna())
cov=[]
prof=[]
axes=[]
pairs=[]
spec=[]
for dataset,domain,r in itertools.product(['batbase','pest','frugivore','neobat'],['arthropod','plant'],['order','prey_family']):
 if domain=='plant' and r=='order':continue
 s=d[(d.dataset==dataset)&(d.domain==domain)&d[r].notna()].copy()
 if s.empty:continue
 s0=s.drop_duplicates(['accepted_key','study',r])
 ss=s0.groupby('accepted_key').agg(works=('study','nunique'),labels=(r,'nunique'))
 elig=ss.query('works>=2 and labels>=2').index
 def count(ix):
  a=m.loc[ix];return [len(a),a.complete_climate_diet.sum(),(a.digit3_mm.notna()&a.digit5_mm.notna()).sum(),a.peak_frequency_khz.notna().sum()]
 cov.append(dict(dataset=dataset,domain=domain,resolution=r,records=len(s),distinct_study_taxon=len(s0),studies=s.study.nunique(),labels=s[r].nunique(),species=len(ss),joint=count(ss.index)[1],digit=count(ss.index)[2],peak=count(ss.index)[3],eligible=len(elig),eligible_joint=count(elig)[1],eligible_digit=count(elig)[2],eligible_peak=count(elig)[3]))
 ss=ss.assign(dataset=dataset,domain=domain,resolution=r); spec.append(ss.reset_index())
 # study-balanced composition
 a=pd.crosstab([s0.accepted_key,s0.study],s0[r]); a=a.div(a.sum(axis=1),axis=0); a=a.groupby(level=0).mean()
 a=a.loc[a.index.intersection(elig)]; a.index.name='accepted_key'
 for k,row in a.iterrows():
  for lab,value in row[row>0].items():prof.append([dataset,domain,r,k,lab,value])
 if dataset=='batbase':
  for site_gate in [False,True]:
   t=s[s.guild.eq(domain)].copy()
   if site_gate:t=t[t.site.ne('')]
   for key,g in t.groupby(['study','site'] if site_gate else ['study']):
    gr={k:set(x[r]) for k,x in g.groupby('accepted_key') if x[r].nunique()>=2}
    for i,j in itertools.combinations(sorted(gr),2):
     u,v=gr[i],gr[j]
     pairs.append(dict(domain=domain,resolution=r,site_gate=site_gate,study=key[0] if isinstance(key,tuple) else key,site=key[1] if site_gate else '',a=i,b=j,congeneric=m.loc[i,'genus']==m.loc[j,'genus'],n_a=len(u),n_b=len(v),jaccard=1-len(u&v)/len(u|v)))
pd.DataFrame(cov).to_csv(O/'coverage.csv',index=False)
pd.concat(spec).to_csv(O/'species_coverage.csv.gz',index=False,compression='gzip')
P=pd.DataFrame(prof,columns=['dataset','domain','resolution','accepted_key','prey_label','study_equal_weight_share']); P.to_csv(O/'profiles.csv.gz',index=False,compression='gzip')
Q=pd.DataFrame(pairs); Q.to_csv(O/'pairs.csv.gz',index=False,compression='gzip')
# Joint compare order/family on same set of pairs
q=Q[(Q.domain=='arthropod')].pivot(index=['site_gate','study','site','a','b','congeneric'],columns='resolution',values='jaccard').dropna().reset_index()
q['family_minus_order']=q.prey_family-q.order
summary=[]
for name,t in [('all',q),('congeneric',q[q.congeneric])]:
 for site,u in t.groupby('site_gate'):
  z=u.groupby('study')[['order','prey_family','family_minus_order']].mean()
  summary.append(dict(panel='same_pairs_arthropod',subset=name,site_gate=site,pairs=len(u),works=len(z),species=len(set(u.a)|set(u.b)),order_study_mean=z.order.mean(),family_study_mean=z.prey_family.mean(),delta_study_mean=z.family_minus_order.mean(),fraction_pairs_family_greater=(u.family_minus_order>0).mean()))
pd.DataFrame(summary).to_csv(O/'matched_pair_resolution.csv',index=False)
s=[]
for (domain,r,site),g in Q.groupby(['domain','resolution','site_gate']):
 for flag,t in [('all',g),('congeneric',g[g.congeneric])]:
  if len(t):
   z=t.groupby('study').jaccard.mean()
   s.append(dict(domain=domain,resolution=r,site_gate=site,subset=flag,pairs=len(t),works=len(z),species=len(set(t.a)|set(t.b)),study_mean_jaccard=z.mean(),median_pair_jaccard=t.jaccard.median(),fraction_pairs_ge_half=(t.jaccard>=.5).mean()))
pd.DataFrame(s).to_csv(O/'pair_summary.csv',index=False)
# Macro matched comparison, descriptive. Climate axes and same-row family FE.
def z(x):return (x-x.mean())/x.std(ddof=0).replace(0,1)
def fit(X,Y):
 X=np.asarray(X,float);Y=np.asarray(Y,float);b=np.linalg.lstsq(X,Y,rcond=None)[0]; return float(((Y-X@b)**2).sum()),np.linalg.matrix_rank(X),b
cl=['bio1_mean','bio4_mean','bio12_mean','bio15_mean']
sets={'digits':['digit3_mm','digit5_mm'],'DIII':['digit3_mm'],'DV':['digit5_mm'],'peak':['peak_frequency_khz'],'acoustic':['peak_frequency_khz','call_bandwidth_khz','call_duration_ms'],'wing':['aspect_ratio','wing_loading_N_m2']}
res=[]; coef=[]
for (dataset,domain,r),p in P.groupby(['dataset','domain','resolution']):
 if dataset!='batbase':continue
 A=p.pivot(index='accepted_key',columns='prey_label',values='study_equal_weight_share').fillna(0)
 a=m.join(A,how='inner')
 guild=(a.diet_invertebrate_pct>=70) if domain=='arthropod' else ((a.diet_fruit_pct+a.diet_nectar_pct)>=70)
 a=a[guild&a.complete_climate_diet]
 for typ,t in sets.items():
  b=a.dropna(subset=cl+['mass_g']+t).copy()
  b=b[(b[['mass_g']+t]>0).all(axis=1)]; b=b[b.family.map(b.family.value_counts())>=2]
  n=len(b); fam=b.family.nunique()
  if n<20:res.append(dict(domain=domain,resolution=r,trait=typ,n=n,families=fam,status='insufficient_n'));continue
  Y=np.sqrt(b[A.columns].to_numpy(float)); Y=Y[:,Y.sum(axis=0)>0]
  ones=np.ones((n,1)); mass=z(np.log(b[['mass_g']])); F=pd.get_dummies(b.family,drop_first=True,dtype=float)
  X=np.column_stack([ones,mass,F]); C=z(b[cl]); T=z(np.log(b[t]))
  e0,r0,_=fit(X,Y); ec,rc,_=fit(np.column_stack([X,C]),Y); et,rt,_=fit(np.column_stack([X,T]),Y); ef,rf,beta=fit(np.column_stack([X,C,T]),Y)
  if n-rf<5 or e0<=0:res.append(dict(domain=domain,resolution=r,trait=typ,n=n,families=fam,status='insufficient_df'));continue
  # adjustment based on residual df; full conditional deltas may be negative
  res.append(dict(domain=domain,resolution=r,trait=typ,n=n,families=fam,status='ok',residual_df=n-rf,climate_partial_R2=(e0-ec)/e0,trait_partial_R2=(e0-et)/e0,trait_given_climate_R2=(ec-ef)/ec,climate_given_trait_R2=(et-ef)/et,trait_given_climate_adj_R2=1-(ef/(n-rf))/(ec/(n-rc)),climate_given_trait_adj_R2=1-(ef/(n-rf))/(et/(n-rt))))
  # scalar directional associations for frequent resource orders on matching rows
  if r=='order':
   for lab in A.columns:
    y=np.sqrt(b[lab].to_numpy(float)); present=(y>0).sum()
    if present<5 or n-present<5:continue
    ee,rr,bb=fit(np.column_stack([X,C,T]),y[:,None])
    for tr,v in zip(t,bb[-len(t):,0]):coef.append(dict(domain=domain,trait_set=typ,trait=tr,prey_order=lab,n=n,present=present,beta=float(v)))
pd.DataFrame(res).to_csv(O/'trait_associations.csv',index=False)
pd.DataFrame(coef).to_csv(O/'order_coefficients.csv',index=False)
print(pd.DataFrame(cov).to_string(index=False))
print(pd.DataFrame(summary).to_string(index=False))
print(pd.DataFrame(s).to_string(index=False))
print(pd.DataFrame(res).to_string(index=False))

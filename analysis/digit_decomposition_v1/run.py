"""Exploratory matched D3–D5–FA decomposition on the current DB."""
from pathlib import Path
import itertools,numpy as np,pandas as pd
from scipy.linalg import null_space,cho_factor,cho_solve
from scipy.optimize import minimize
from scipy.stats import rankdata,t as td,spearmanr
O=Path(__file__).resolve().parent; R=O.parents[1];DB=R/'database/tables'
def read(x):return pd.read_csv(DB/(x+'.csv.gz'),low_memory=False)
T=read('traits').set_index('accepted_key');S=read('species').set_index('accepted_key')
L=read('trait_values')
fields=['digit3_mm','digit5_mm','forearm_mm']
# Only traceable source-specific complete triplets; exclude unreviewed copies, imputed/range values and flagged source anomaly.
ok=L.source.str.contains(r'Castillo-Figueroa 2020|Husson 1962|Byamungu et al. 2021|Roemer et al. 2019 table IV|EuroBaTrait.*CACCHI',regex=True,na=False)
x=L[ok&L.trait.isin(fields)&(L.estimated==0)&L.accepted_key.notna()&(L.unit=='mm')&(L.value>0)&~L.life_stage.fillna('').str.contains('subadult|juvenile',case=False)].copy()
x=x[~((x.accepted_key=='molossops_temminckii')&x.source.str.contains('Castillo'))]
x=x[~x.note.fillna('').str.startswith('hold')]
x['specimen']=x.specimen.fillna('source_summary')
x['source_class']=x.source.str.split(',').str[0]
# Strictly pair specimen or source-summary group. Do not merge separate studies to infer absolute lengths.
idx=['accepted_key','source','specimen']
m=x.pivot_table(index=idx,columns='trait',values='value',aggfunc='mean').dropna(subset=fields)
n=x.pivot_table(index=idx,columns='trait',values='n',aggfunc='min').reindex(m.index)
m['min_n']=n.reindex(columns=fields).min(axis=1,skipna=False)
m=m.reset_index();m['ratio']=m.digit3_mm/m.digit5_mm
# No ratio-based trimming aside from published anomaly exclusions. Check range.
m.to_csv(O/'paired_source_rows.csv',index=False)
for f in fields:m['log_'+f]=np.log(m[f])
lf=['log_'+f for f in fields]
def aggregate(h):
 a=h.groupby(['accepted_key','source'])[lf].mean().reset_index()
 b=a.groupby('accepted_key')[lf].mean()
 b['sources']=a.groupby('accepted_key').source.nunique()
 b['d3']=b['log_digit3_mm'];b['d5']=b['log_digit5_mm'];b['fa']=b['log_forearm_mm']
 b['ratio']=b.d3-b.d5;b['extent']=(b.d3+b.d5)/2-b.fa
 b['d3_rel']=b.d3-b.fa;b['d5_rel']=b.d5-b.fa
 b['mass']=np.log(T.mass_g);b['family']=S.family;b['guild']=T.foraging_group;b['peak']=-np.log(T.peak_frequency_khz)
 return b
ms={'direct':aggregate(m),'castillo':aggregate(m[m.source.str.contains('Castillo')]),'castillo_n3':aggregate(m[m.source.str.contains('Castillo')&(m.min_n>=3)])}
for nm,v in ms.items():v.assign(source_set=nm).reset_index().to_csv(O/('traits_'+nm+'.csv'),index=False)
a=read('forest_species')
a=a[~a.landscape_id.isin(['Greensboro','Morro_do_Elefante'])&~a.panel.str.contains('A[+]:erasmy|A:Madre_Selva_2012')&a.value_kind.str.startswith('share')].copy()
a=a.groupby(['landscape_id','method','accepted_key']).agg(y=('upper_share','mean'),records=('records','sum')).reset_index().rename(columns={'landscape_id':'forest','accepted_key':'key'})
a['genus']=a.key.str.split('_').str[0]
# Exact-key phylogeny, no family/genus fallback. Missing tips retained in nonphylogenetic models only.
p=np.load(O.parent/'voice_bone_v1/inputs/phylogeny_mean20.npz',allow_pickle=True);A=p['K'];names=list(p['names']);aliases=pd.read_csv(O.parent/'new_sources_v1/inputs/keys.csv')
look={k:k for k in names}
for r in aliases.itertuples():
 if r.taxon_key in names and r.accepted_key not in look:look[r.accepted_key]=r.taxon_key
def prep(g,minimum=4):
 h=g.dropna(subset=['y','d3','d5','fa','mass']).copy()
 return h[h.groupby('forest').key.transform('size')>=minimum].reset_index(drop=True)
def rank(h):return h.groupby('forest').y.transform(lambda v:(rankdata(v)-1)/(len(v)-1)-.5).values
def cen(h,X):return X-pd.DataFrame(X).groupby(h.forest.reset_index(drop=True)).transform('mean').values
def mat(h,terms):return cen(h,h[terms].values)
def wt(h):return 1/np.sqrt(h.groupby('forest').key.transform('size').values)
def reg(h,terms):
 X=mat(h,terms);Y=rank(h);w=wt(h)
 b=np.linalg.lstsq(X*w[:,None],Y*w,rcond=None)[0]
 return b
def pv(h,terms,model):
 X=mat(h,terms);Y=rank(h);w=wt(h);X=X*w[:,None];Y=Y*w
 if np.linalg.matrix_rank(X)<X.shape[1]:return []
 b=np.linalg.lstsq(X,Y,rcond=None)[0];e=Y-X@b;G=h.forest.nunique();k=pd.factorize(h.forest)[0];inv=np.linalg.inv(X.T@X)
 sc=np.vstack([np.bincount(k,X[:,j]*e,minlength=G) for j in range(X.shape[1])]);V=G/(G-1)*inv@sc@sc.T@inv
 se=np.sqrt(np.maximum(0,np.diag(V)));ci=td.ppf(.975,G-1)*se
 return [(term,b[j]*np.log(1.1),(b[j]-ci[j])*np.log(1.1),(b[j]+ci[j])*np.log(1.1)) for j,term in enumerate(terms)]
def phyfit(h,terms):
 h=prep(h[h.key.isin(look)]);keys=sorted(h.key.unique())
 if h.forest.nunique()<4 or len(keys)<=len(terms)+3:return [],h
 # exact tip matches only; discard any duplicate tip mapping
 ix=[names.index(look[z]) for z in keys]
 if len(set(ix))!=len(ix):return [],h
 P=pd.get_dummies(h.forest,dtype=float).values;Q=null_space(P.T).T
 V=pd.get_dummies(h.key,dtype=float).reindex(columns=keys).values;V=Q@V
 K=A[np.ix_(ix,ix)];U=[V@V.T,V@K@V.T]
 X=Q@h[terms].values;Y=Q@rank(h)
 if np.linalg.matrix_rank(X)<len(terms):return [],h
 Z=null_space(X.T);r=Z.T@Y;H=np.array([Z.T@k@Z for k in U]);I=np.eye(len(r))
 def obj(z):
  C=cho_factor(I+np.tensordot(z,H,axes=1));v=cho_solve(C,r);s=r@v/len(r)
  return 2*np.log(np.diag(C[0])).sum()+len(r)*np.log(s)
 z=minimize(obj,[.25,.25],bounds=[(0,10000)]*2,method='L-BFGS-B').x
 C=cho_factor(np.eye(len(Y))+np.tensordot(z,np.array(U),axes=1));W=cho_solve(C,X);inv=np.linalg.inv(X.T@W);b=inv@W.T@Y;e=Y-X@b;s=e@cho_solve(C,e)/(len(Y)-len(terms));se=np.sqrt(np.diag(inv)*s)
 ci=td.ppf(.975,h.forest.nunique()-1)*se
 return [(t,b[j]*np.log(1.1),(b[j]-ci[j])*np.log(1.1),(b[j]+ci[j])*np.log(1.1)) for j,t in enumerate(terms)],h
models={'size':['fa','mass'],'size_D3':['fa','mass','d3'],'size_D5':['fa','mass','d5'],'size_ratio':['fa','mass','ratio'],'joint':['fa','mass','d3','d5'],'contrast_extent':['fa','mass','ratio','extent'],'ratio_only':['ratio'],'D3rel_only':['d3_rel'],'D5rel_only':['d5_rel']}
coverage=[];coef=[];cv=[]
for source,trait in ms.items():
 g=a.join(trait,on='key');cap=g[g.method=='capture'];rec=g[(g.method=='acoustic')&~g.family.isin(['Rhinolophidae','Hipposideridae'])&~g.key.isin(['pteronotus_parnellii','pteronotus_alitonus','pteronotus_rubiginosus'])& (g.key.map(T.diet_invertebrate_pct)>=90)]
 samples={'phyllo':cap[cap.family=='Phyllostomidae'],'fruit':cap[(cap.family=='Phyllostomidae')&(cap.guild=='fruit')],'capture_all':cap,'acoustic_insect':rec}
 for lab,d in samples.items():
  for minimum in [4,3]:
   h=prep(d,minimum)
   coverage.append([source,lab,minimum,len(h),h.forest.nunique(),h.key.nunique(),h.genus.nunique(),h.family.nunique()])
   if h.forest.nunique()<4:continue
   for name,terms in models.items():
    for term,b,lo,hi in pv(h,terms,name):coef.append([source,lab,minimum,'forest_cluster',name,term,h.forest.nunique(),h.key.nunique(),b,lo,hi])
    # phylogenetic matched subset; only main minimum and joint / contrast / ratio model
    if minimum==4 and name in ['joint','contrast_extent','size_ratio'] and lab in ['phyllo','fruit','acoustic_insect']:
     r,hh=phyfit(h,terms)
     for term,b,lo,hi in r:coef.append([source,lab,minimum,'phylo_reml',name,term,hh.forest.nunique(),hh.key.nunique(),b,lo,hi])
   for mode in ['forest','forest_genus']:
    for f in sorted(h.forest.unique()):
     train=h[h.forest!=f];v=h[h.forest==f].reset_index(drop=True)
     if mode=='forest_genus':train=train[~train.genus.isin(v.genus)]
     train=prep(train,minimum)
     if train.forest.nunique()<2:
      cv.append([source,lab,minimum,mode,f,'not_estimable',len(train),train.forest.nunique(),len(v),np.nan,np.nan]);continue
     Y=rank(v)
     for name,terms in models.items():
      X=mat(train,terms)
      if np.linalg.matrix_rank(X)<len(terms):continue
      b=reg(train,terms);pred=mat(v,terms)@b
      cv.append([source,lab,minimum,mode,f,name,len(train),train.forest.nunique(),len(v),np.mean((Y-pred)**2),spearmanr(Y,pred).statistic if np.ptp(pred)>1e-10 and np.ptp(Y)>0 else np.nan])
   # genus-matched contrasts of D3/D5 adjusting FA and mass (common forest rank scale)
   if minimum==4:
    h=h.assign(block=h.forest+'|'+h.genus)
    hh=h[h.groupby('block').key.transform('size')>=2].copy();hh['original_rank']=pd.Series(rank(h),index=h.index).loc[hh.index]
    if hh.forest.nunique()>=4:
     for name in ['size_ratio','joint','contrast_extent']:
      terms=models[name];u=hh[terms+['original_rank']].groupby(hh.block).transform(lambda v:v-v.mean()).values;w=wt(hh);X=u[:,:-1]*w[:,None];Y=u[:,-1]*w
      if np.linalg.matrix_rank(X)<len(terms):continue
      b=np.linalg.lstsq(X,Y,rcond=None)[0];e=Y-X@b;G=hh.forest.nunique();k=pd.factorize(hh.forest)[0];inv=np.linalg.inv(X.T@X);sc=np.vstack([np.bincount(k,X[:,j]*e,minlength=G) for j in range(X.shape[1])]);V=G/(G-1)*inv@sc@sc.T@inv;ci=td.ppf(.975,G-1)*np.sqrt(np.maximum(0,np.diag(V)))
      for j,term in enumerate(terms):coef.append([source,lab,minimum,'within_genus',name,term,G,hh.key.nunique(),b[j]*np.log(1.1),(b[j]-ci[j])*np.log(1.1),(b[j]+ci[j])*np.log(1.1)])
pd.DataFrame(coverage,columns=['source','sample','min_species','rows','forests','species','genera','families']).to_csv(O/'coverage.csv',index=False)
pd.DataFrame(coef,columns=['source','sample','min_species','method','model','term','forests','species','beta_10pct','lo','hi']).to_csv(O/'coefficients.csv',index=False)
h=pd.DataFrame(cv,columns=['source','sample','min_species','holdout','held','model','train_rows','train_forests','test_rows','mse','rho']);h.to_csv(O/'holdout.csv.gz',index=False,compression={'method':'gzip','mtime':0})
h[h.model!='not_estimable'].groupby(['source','sample','min_species','holdout','model']).agg(folds=('held','size'),mse=('mse','mean'),rho=('rho','mean')).reset_index().to_csv(O/'summary.csv',index=False)

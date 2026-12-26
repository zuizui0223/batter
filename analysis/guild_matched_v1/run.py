"""Exploratory continuation of digit_decomposition_v1, matched-guild and food-link tests."""
from pathlib import Path
import re,itertools
import numpy as np,pandas as pd
from scipy.stats import rankdata,t
from scipy.linalg import null_space,cho_factor,cho_solve
from scipy.optimize import minimize
O=Path(__file__).resolve().parent; R=O.parents[1]; DB=R/'database/tables'
def read(f):return pd.read_csv(DB/(f+'.csv.gz'),low_memory=False)
T=read('traits').set_index('accepted_key')
A=read('forest_species')
A=A[~A.landscape_id.isin(['Greensboro','Morro_do_Elefante'])&~A.panel.str.contains('A[+]:erasmy|A:Madre_Selva_2012')&A.value_kind.str.startswith('share')&(A.method=='capture')].copy()
# Exact source/panel keys from primary layer records; every row must have positive effort.
L=read('layer_records');L=L[(L.method=='capture')&(L.primary_representation==1)].copy()
L['good_effort']=L.effort.notna()&(L.effort>0)
E=L.groupby(['landscape_id','source_id','panel']).good_effort.all()
A['known']=[bool(E.get(tuple(str(r.panel).split('|')[:3]),False)) if len(str(r.panel).split('|'))>=3 else False for r in A.itertuples()]
# Does not resolve mist-net detectability; pooled labels without exact provenance are excluded.
D=pd.read_csv(O.parent/'digit_decomposition_v1/traits_direct.csv').set_index('accepted_key')
phy=np.load(O.parent/'voice_bone_v1/inputs/phylogeny_mean20.npz',allow_pickle=True)
names=list(phy['names']);K=phy['K']; aliases=pd.read_csv(O.parent/'new_sources_v1/inputs/keys.csv')
look={k:k for k in names}
for r in aliases.itertuples():
 if r.taxon_key in names and r.accepted_key not in look:look[r.accepted_key]=r.taxon_key
foods=read('food_links'); foods=foods[(foods.food_kind=='plant')&foods.accepted_key.notna()&foods.food.notna()].copy()
# Conservative lexical binomials, no synonym resolution; same genus includes unidentified species.
foods['gen']=foods.food.str.strip().str.extract(r'^([A-Z][a-z]+)(?:[ _]|$)')[0]
foods['bin']=foods.food.str.strip().str.extract(r'^([A-Z][a-z]+ [a-z][a-z-]+)(?:\s|$)')[0]
foods.loc[foods['bin'].str.split().str[1].isin(['sp','spp','cf','aff','indet','unknown']), 'bin']=np.nan
foods=foods[foods.gen.notna()]
foodsets={c:foods.dropna(subset=[c]).groupby('accepted_key')[c].agg(set).to_dict() for c in ['gen','bin']}
# Study-locality key only when explicit locality is provided. Presence, never sum counts.
local=foods.dropna(subset=['study','locality','bin']).copy()
local=local[local.locality.str.strip().ne('') & local.study.str.strip().ne('')]
local['lk']=local.study.str.strip()+'|'+local.locality.str.strip()+'|'+local.bin
localsets=local.groupby('accepted_key').lk.agg(set).to_dict()
models={'size':['fa','mass'],'ratio_only':['ratio'],'size_ratio':['fa','mass','ratio'],'joint':['fa','mass','d3','d5']}
def make(source,effort=False):
 d=pd.read_csv(O.parent/'digit_decomposition_v1'/('traits_'+source+'.csv')).set_index('accepted_key')
 a=A[A.known] if effort else A
 h=a.groupby(['landscape_id','accepted_key']).agg(y=('upper_share','mean'),records=('records','sum')).reset_index().rename(columns={'landscape_id':'forest','accepted_key':'key'}).join(d,on='key')
 h=h[(h.family=='Phyllostomidae')].dropna(subset=['y','guild','fa','mass','d3','d5'])
 h=h[h.groupby('forest').key.transform('size')>=4].copy()
 h['rank']=h.groupby('forest').y.transform(lambda v:(rankdata(v)-1)/(len(v)-1)-.5)
 h['genus']=h.key.str.split('_').str[0]
 return h.reset_index(drop=True)
def pairs(h):
 out=[]
 for f,d in h.groupby('forest'):
  for a,b in itertools.combinations(d.sort_values('key').itertuples(),2):
   if a.guild!=b.guild:continue
   ga,gb=[foodsets['gen'].get(k,set()) for k in [a.key,b.key]]; sa,sb=[foodsets['bin'].get(k,set()) for k in [a.key,b.key]]
   la,lb=[localsets.get(k,set()) for k in [a.key,b.key]]
   r=dict(forest=f,a=a.key,b=b.key,guild=a.guild,samegen=a.genus==b.genus,rank=a.rank-b.rank,y=a.y-b.y,ng_a=len(ga),ng_b=len(gb),ns_a=len(sa),ns_b=len(sb),same_plant_genus=len(ga&gb),same_plant_bin=len(sa&sb),same_study_locality_bin=len(la&lb),jaccard=len(ga&gb)/len(ga|gb) if ga and gb else np.nan)
   da=T.loc[a.key,['diet_fruit_pct','diet_nectar_pct','diet_invertebrate_pct','diet_vertebrate_pct']].astype(float).values
   db=T.loc[b.key,['diet_fruit_pct','diet_nectar_pct','diet_invertebrate_pct','diet_vertebrate_pct']].astype(float).values
   r['diet_l1']=np.abs(da-db).sum() if np.isfinite(da).all() and np.isfinite(db).all() else np.nan
   for k in ['fa','mass','ratio','d3','d5']:r[k]=getattr(a,k)-getattr(b,k)
   out.append(r)
 return pd.DataFrame(out)
def fit(p,terms,outcome):
 if p.empty:return None
 x=p[terms].values;y=p[outcome].values;w=1/np.sqrt(p.groupby('forest').a.transform('size').values);x=x*w[:,None];y=y*w
 if np.linalg.matrix_rank(x)<len(terms):return None
 return np.linalg.lstsq(x,y,rcond=None)[0]
def jk(p,terms,outcome):
 b=fit(p,terms,outcome)
 if b is None:return []
 bs=[]
 for units in [sorted(p.forest.unique()),sorted(set(p.a)|set(p.b))]:
  vals=[]
  for u in units:
   q=p[p.forest!=u] if u in set(p.forest) else p[(p.a!=u)&(p.b!=u)]
   v=fit(q,terms,outcome)
   if v is not None:vals.append(v)
  if len(vals)!=len(units) or len(vals)<4:bs.append(np.full(len(terms),np.nan));continue
  v=np.array(vals);bs.append(np.sqrt((len(v)-1)/len(v)*((v-v.mean(axis=0))**2).sum(axis=0)))
 n=min(p.forest.nunique(),len(set(p.a)|set(p.b)))
 se=np.maximum(bs[0],bs[1]);ci=t.ppf(.975,n-1)*se
 return [(k,b[i]*np.log(1.1),(b[i]-ci[i])*np.log(1.1),(b[i]+ci[i])*np.log(1.1),bs[0][i]*np.log(1.1),bs[1][i]*np.log(1.1)) for i,k in enumerate(terms)]
def phyfit(h,terms,outcome,block):
 h=h[h.key.isin(look)].copy();h=h[h.groupby(block).key.transform('size')>=2]
 keys=sorted(h.key.unique());ix=[names.index(look[z]) for z in keys]
 if len(keys)<len(terms)+4 or len(ix)!=len(set(ix)):return [],h
 Q=null_space(pd.get_dummies(h[block],dtype=float).values.T).T; V=Q@pd.get_dummies(h.key,dtype=float).reindex(columns=keys).values
 X=Q@h[terms].values;Y=Q@h[outcome].values
 if np.linalg.matrix_rank(X)<len(terms) or len(Y)<=len(terms)+3:return [],h
 U=np.array([V@V.T,V@K[np.ix_(ix,ix)]@V.T])
 Z=null_space(X.T);r=Z.T@Y;H=np.array([Z.T@u@Z for u in U]);I=np.eye(len(r))
 def obj(z):
  C=cho_factor(I+np.tensordot(z,H,axes=1));s=r@cho_solve(C,r)/len(r)
  return 2*np.log(np.diag(C[0])).sum()+len(r)*np.log(s)
 opt=minimize(obj,[.25,.25],bounds=[(0,10000)]*2,method='L-BFGS-B')
 C=cho_factor(np.eye(len(Y))+np.tensordot(opt.x,U,axes=1));W=cho_solve(C,X);inv=np.linalg.inv(X.T@W);b=inv@W.T@Y;e=Y-X@b;s=e@cho_solve(C,e)/(len(Y)-len(terms));ci=t.ppf(.975,h.forest.nunique()-1)*np.sqrt(np.diag(inv)*s)
 return [(k,b[i]*np.log(1.1),(b[i]-ci[i])*np.log(1.1),(b[i]+ci[i])*np.log(1.1),opt.success) for i,k in enumerate(terms)],h
def panels(p):
 fruit=p[p.guild=='fruit']; return {'same_guild':p,'fruit':fruit,'nonfruit':p[p.guild!='fruit'],'same_guild_same_genus':p[p.samegen],'same_guild_diet_l1_le20':p[p.diet_l1<=20],'fruit_shared_genus':fruit[(fruit.ng_a>=3)&(fruit.ng_b>=3)&(fruit.same_plant_genus>=1)],'fruit_shared_binomial':fruit[(fruit.ns_a>=3)&(fruit.ns_b>=3)&(fruit.same_plant_bin>=1)],'fruit_same_study_locality':fruit[fruit.same_study_locality_bin>=1],'fruit_both_documented':fruit[(fruit.ng_a>=3)&(fruit.ng_b>=3)]}
def cv(p,terms,outcome,mode,f):
 test=p[p.forest==f];train=p[p.forest!=f]
 if mode=='forest_genus':
  gg=set(test.a.str.split('_').str[0])|set(test.b.str.split('_').str[0]);train=train[~train.a.str.split('_').str[0].isin(gg)&~train.b.str.split('_').str[0].isin(gg)]
 if train.forest.nunique()<2:return
 b=fit(train,terms,outcome)
 if b is None:return
 pred=test[terms].values@b;obs=test[outcome].values; non=np.abs(obs)>1e-12
 return len(train),train.forest.nunique(),len(test),np.mean((pred-obs)**2),np.mean(np.sign(pred[non])==np.sign(obs[non])) if non.any() else np.nan
co=[];ph=[];cov=[];cvrows=[]
for src,eff in [('direct',False),('castillo',False),('castillo_n3',False),('direct',True)]:
 source=src+('_effort_complete' if eff else '');h=make(src,eff);p=pairs(h)
 if source=='direct':p.to_csv(O/'pairs.csv',index=False)
 for label,q in panels(p).items():
  nsp=len(set(q.a)|set(q.b)); cov.append([source,label,len(q),q.forest.nunique(),nsp,len(q[['a','b']].drop_duplicates())])
  if q.forest.nunique()<4 or nsp<6:continue
  for outcome in ['rank','y']:
   for model,terms in models.items():
    for k,b,lo,hi,sf,ss in jk(q,terms,outcome):co.append([source,label,outcome,model,k,b,lo,hi,sf,ss])
    if outcome=='rank' and source=='direct':
     for mode in ['forest','forest_genus']:
      for f in sorted(q.forest.unique()):
       rr=cv(q,terms,outcome,mode,f)
       if rr:cvrows.append([source,label,mode,f,model,*rr])
 for label,z,block in [('same_guild',h,'block'),('fruit',h[h.guild=='fruit'].copy(),'block'),('same_guild_same_genus',h,'block')]:
  z=z.copy();z['block']=z.forest+'|'+z.guild+(('|'+z.genus) if label=='same_guild_same_genus' else '')
  for outcome in ['rank','y']:
   for model in ['size_ratio','joint']:
    rr,zz=phyfit(z,models[model],outcome,block)
    for k,b,lo,hi,ok in rr:ph.append([source,label,outcome,model,k,len(zz),zz.forest.nunique(),zz.key.nunique(),b,lo,hi,ok])
pd.DataFrame(cov,columns=['source','panel','rows','forests','species','unique_pairs']).to_csv(O/'coverage.csv',index=False)
pd.DataFrame(co,columns=['source','panel','outcome','model','term','beta10','lo','hi','se_forest','se_species']).to_csv(O/'effects.csv',index=False)
pd.DataFrame(ph,columns=['source','panel','outcome','model','term','rows','forests','species','beta10','lo','hi','converged']).to_csv(O/'phylo.csv',index=False)
v=pd.DataFrame(cvrows,columns=['source','panel','holdout','forest','model','train_rows','train_forests','test_rows','mse','accuracy']);v.to_csv(O/'holdout.csv',index=False)
# report equal-forest performance on common folds only
v=v[v.groupby(['source','panel','holdout','forest']).model.transform('nunique')==len(models)]
v.groupby(['source','panel','holdout','model']).agg(folds=('forest','nunique'),mse=('mse','mean'),accuracy=('accuracy','mean')).reset_index().to_csv(O/'summary.csv',index=False)

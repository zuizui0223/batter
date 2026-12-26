"""Joint morphological/acoustic predictors of sampled vertical-use profiles."""
from pathlib import Path
import itertools,json
import numpy as np,pandas as pd
from scipy.stats import t
from scipy.linalg import null_space,cho_factor,cho_solve
from scipy.optimize import minimize
O=Path(__file__).resolve().parent; R=O.parents[1];DB=R/'database/tables'
def read(f):return pd.read_csv(DB/(f+'.csv.gz'),low_memory=False)
T=read('traits').set_index('accepted_key'); S=read('species').set_index('accepted_key')
B=read('trait_basis').query("trait=='digit3_over_digit5'").set_index('accepted_key').basis
F=['finger','peak','band','mass']; acoustic_families=['Rhinolophidae','Hipposideridae']
U=pd.DataFrame(index=T.index)
U['finger']=np.log(T.digit3_over_digit5.where(T.digit3_over_digit5>0).where(B.isin(['used in the synthesis','measured digits','one adult CT specimen'])))
for i,j in [('peak','peak_frequency_khz'),('band','call_bandwidth_khz'),('mass','mass_g')]:U[i]=np.log(T[j].where(T[j]>0))
U['family']=S.family; U['genus']=S.genus; U['insect']=T.diet_invertebrate_pct>=90; U['guild']=T.foraging_group
# Standardize each predictor across DB species with all four traits. Same scale in all panels.
scale=U[F].dropna().std(); mean=U[F].dropna().mean(); U[F]=(U[F]-mean)/scale
pd.DataFrame({'mean_log':mean,'sd_log':scale}).to_csv(O/'scaling.csv')
P=read('layer_records')
P=P[(P.primary_representation==1)&P.method.isin(['capture','acoustic','detection'])&(P.n_layers>=3)&P.accepted_key.notna()].copy()
audit=[]; rows=[]
for idx,g in P.groupby(['method','landscape_id','source_id','panel','accepted_key'],dropna=False):
 method,forest,source,panel,key=idx;L=int(g.n_layers.max())
 reason='eligible'
 if g.n_layers.nunique()!=1 or len(g)!=L or set(g.layer_rank)!=set(range(L)):reason='incomplete_or_duplicate_strata'
 elif g['count'].isna().any() or (g['count']<0).any():reason='not_complete_counts'
 elif g['count'].sum()<1:reason='zero_total'
 # Effort is required for all strata with common units; no partial correction.
 eff=bool(g.effort.notna().all() and (g.effort>0).all() and g.effort_unit.nunique()==1)
 if not eff and g.effort.notna().any():reason='partial_or_incommensurate_effort'
 audit.append([*idx,L,eff,reason])
 if reason!='eligible':continue
 g=g.sort_values('layer_rank');n=g['count'].values.astype(float);e=g.effort.values if eff else np.ones(L);q=n/e;q=q/q.sum()
 # BDFFP um/lm ordering in database ambiguous; not primary inferential panel.
 for order in (['db_order','swap_middle'] if source.startswith('A2:bdffp_2020') else ['db_order']):
  p=q.copy()
  if order=='swap_middle':p[[1,2]]=p[[2,1]]
  z=np.linspace(0,1,L); mu=p@z; va=p@((z-mu)**2); entropy=-np.sum(p[p>0]*np.log(p[p>0]))/np.log(L)
  rows.append(dict(method=method,forest=forest,source=source,panel=panel,key=key,L=L,effort=eff,n=n.sum(),order=order,center=mu,width=np.sqrt(va),entropy=entropy,shape=va/(mu*(1-mu)) if 1e-9<mu<1-1e-9 else np.nan,profile=json.dumps(p.tolist())))
pd.DataFrame(audit,columns=['method','forest','source','panel','key','layers','effort','status']).to_csv(O/'profile_audit.csv',index=False)
d=pd.DataFrame(rows).join(U,on='key');d['block']=d.method+'|'+d.forest+'|'+d.source+'|'+d.panel
d.to_csv(O/'profiles.csv',index=False)
# Binary forest DB: central position and two-bin overlap only; not independent width.
A=read('forest_species');A=A[~A.landscape_id.isin(['Greensboro','Morro_do_Elefante'])&~A.panel.str.contains('A[+]:erasmy|A:Madre_Selva_2012')&A.value_kind.str.startswith('share')&A.method.isin(['capture','acoustic'])].copy()
# Do not combine distinct panels into artificial profile. Same source panel and key duplicates flagged.
a=A.groupby(['method','landscape_id','panel','accepted_key']).agg(center=('upper_share','mean'),n=('records','sum')).reset_index().rename(columns={'landscape_id':'forest','accepted_key':'key'})
a=a[a.center.between(0,1)];a['profile']=a.center.map(lambda v:json.dumps([1-v,v]));a['block']=a.method+'|'+a.forest+'|'+a.panel;a=a.join(U,on='key')
a.to_csv(O/'binary_profiles.csv',index=False)
# Main estimands: panel-centered within-forest species comparisons, equal forest weight.
def prep(h, cols, minimum=4):
 h=h.dropna(subset=cols).copy();h=h[h.groupby('block').key.transform('size')>=minimum];return h.reset_index(drop=True)
def matrix(h,cols,y):
 v=h[cols+[y]].groupby(h.block).transform('mean');z=h[cols+[y]]-v;w=1/np.sqrt(h.groupby('forest').key.transform('size').values)
 return z[cols].values*w[:,None],z[y].values*w
def fit(h,cols,y):
 if len(h)==0:return None
 x,z=matrix(h,cols,y)
 if np.linalg.matrix_rank(x)<len(cols):return None
 return np.linalg.lstsq(x,z,rcond=None)[0]
def jk(h,cols,y,pair=False):
 b=fit(h,cols,y)
 if b is None:return []
 units=[h.forest.unique(), sorted(set(h.a)|set(h.b)) if pair else h.key.unique()];se=[]
 for axis,un in enumerate(units):
  ls=[]
  for u in un:
   k=h[h.forest!=u] if axis==0 else (h[(h.a!=u)&(h.b!=u)] if pair else h[h.key!=u])
   k=k[k.groupby('block').key.transform('size')>=2]
   v=fit(k,cols,y)
   if v is None:break
   ls.append(v)
  if len(ls)!=len(un) or len(ls)<3:se.append(np.full(len(cols),np.nan));continue
  ls=np.array(ls);se.append(np.sqrt((len(ls)-1)/len(ls)*((ls-ls.mean(0))**2).sum(0)))
 ci=t.ppf(.975,min(map(len,units))-1)*np.maximum(*se)
 return [(c,b[j],b[j]-ci[j],b[j]+ci[j],se[0][j],se[1][j]) for j,c in enumerate(cols)]
phy=np.load(O.parent/'voice_bone_v1/inputs/phylogeny_mean20.npz',allow_pickle=True);names=list(phy['names']);K=phy['K'];aliases=pd.read_csv(O.parent/'new_sources_v1/inputs/keys.csv');look={x:x for x in names}
for r in aliases.itertuples():
 if r.taxon_key in names and r.accepted_key not in look:look[r.accepted_key]=r.taxon_key
def phyfit(h,cols,y):
 h=prep(h[h.key.isin(look)],cols+[y],3);keys=sorted(h.key.unique());ix=[names.index(look[k]) for k in keys]
 if len(keys)<len(cols)+5 or len(ix)!=len(set(ix)) or h.forest.nunique()<3:return [],h
 Q=null_space(pd.get_dummies(h.block,dtype=float).values.T).T
 V=Q@pd.get_dummies(h.key,dtype=float).reindex(columns=keys).values;X=Q@h[cols].values;Y=Q@h[y].values
 if np.linalg.matrix_rank(X)<len(cols) or len(Y)<=len(cols)+3:return [],h
 H=np.array([V@V.T,V@K[np.ix_(ix,ix)]@V.T]);Z=null_space(X.T);r=Z.T@Y;G=np.array([Z.T@u@Z for u in H]);I=np.eye(len(r))
 def obj(z):
  C=cho_factor(I+np.tensordot(z,G,axes=1));return 2*np.log(np.diag(C[0])).sum()+len(r)*np.log(max(r@cho_solve(C,r)/len(r),1e-15))
 opt=minimize(obj,[.25,.25],bounds=[(0,10000)]*2,method='L-BFGS-B');C=cho_factor(np.eye(len(Y))+np.tensordot(opt.x,H,axes=1))
 W=cho_solve(C,X);inv=np.linalg.inv(X.T@W);b=inv@W.T@Y;e=Y-X@b;s=e@cho_solve(C,e)/(len(Y)-len(cols));ci=t.ppf(.975,h.forest.nunique()-1)*np.sqrt(np.diag(inv)*s)
 return [(c,b[j],b[j]-ci[j],b[j]+ci[j],bool(opt.success)) for j,c in enumerate(cols)],h
def pairframe(h):
 out=[]
 for b,g in h.groupby('block'):
  for r,s in itertools.combinations(g.sort_values('key').itertuples(),2):
   p,q=np.array(json.loads(r.profile)),np.array(json.loads(s.profile));o=dict(block=b,forest=r.forest,key=r.key+'|'+s.key,a=r.key,b=s.key,ga=r.genus,gb=s.genus,overlap=np.minimum(p,q).sum(),center_gap=abs(r.center-s.center),samefamily=float(r.family==s.family))
   for c in F:o[c]=abs(getattr(r,c)-getattr(s,c))
   out.append(o)
 return pd.DataFrame(out)
def cv(h,cols,y,mode,pair):
 out=[]
 for f in sorted(h.forest.unique()):
  v=h[h.forest==f];tr=h[h.forest!=f]
  if mode=='forest_genus':
   if pair:
    gg=set(v.ga)|set(v.gb);tr=tr[~tr.ga.isin(gg)&~tr.gb.isin(gg)]
   else:tr=tr[~tr.genus.isin(v.genus)]
  tr=tr[tr.groupby('block').key.transform('size')>=2]
  if tr.forest.nunique()<2:continue
  b=fit(tr,cols,y)
  if b is None:continue
  x,z=matrix(v,cols,y);pred=x@b
  # equal forest weight already applied; sum = mean for held single forest
  out.append([f,float(np.sum((pred-z)**2)),float(np.sum(z**2)),len(v)])
 return out
def group(h):
 return {'all':h,'capture':h[h.method=='capture'],'acoustic':h[h.method=='acoustic'],'phyllo_capture':h[(h.method=='capture')&(h.family=='Phyllostomidae')],'insect_acoustic':h[(h.method=='acoustic')&h.insect&~h.family.isin(acoustic_families)&~h.key.isin(['pteronotus_parnellii','pteronotus_alitonus','pteronotus_rubiginosus'])]}
base=d[(d.n>=10)&(d.order=='db_order')&~d.source.str.startswith('A2:bdffp_2020')]
sets={'multi_primary':base,'multi_effort':base[base.effort],'multi_n20':base[base.n>=20],'multi_with_bdffp':d[(d.n>=10)&(d.order=='db_order')],'multi_swap_bdffp':d[(d.n>=10)&(~d.source.str.startswith('A2:bdffp_2020')|(d.order=='swap_middle'))],'binary':a[a.n>=10]}
cov=[];co=[];ph=[];cvrows=[];pairs=[]
models={'size':['mass'],'joint':F,'drop_finger':['peak','band','mass'],'drop_peak':['finger','band','mass'],'drop_band':['finger','peak','mass']}
for lab,h0 in sets.items():
 for gl,h1 in group(h0).items():
  for outcome in ['center','width','entropy','shape','overlap']:
   if lab=='binary' and outcome not in ['center','overlap']:continue
   h=prep(h1,F+(['center'] if outcome=='overlap' else [outcome]),4)
   nsp=h.key.nunique();nfore=h.forest.nunique();blocks=h.block.nunique();npair=0
   if outcome=='overlap' and not h.empty:
    p=pairframe(h);npair=len(p)
    if lab in ['multi_primary','binary'] and gl=='all':pairs.append(p.assign(dataset=lab))
    h=p
   cov.append([lab,gl,outcome,len(h),nfore,nsp,blocks,npair])
   if nfore<3 or nsp<10 or len(h)<12:continue
   for k,b,lo,hi,sf,ss in jk(h,F,outcome,outcome=='overlap'):co.append([lab,gl,outcome,'joint',k,b,lo,hi,sf,ss])
   if outcome=='overlap' and lab!='binary':
    for k,b,lo,hi,sf,ss in jk(h,F+['samefamily','center_gap'],outcome,True):co.append([lab,gl,outcome,'center_family_adjusted',k,b,lo,hi,sf,ss])
   elif lab in ['multi_primary','multi_effort','binary'] and outcome in ['center','width']:
    rr,hh=phyfit(h,F,outcome)
    for k,b,lo,hi,ok in rr:ph.append([lab,gl,outcome,k,len(hh),hh.forest.nunique(),hh.key.nunique(),b,lo,hi,ok])
    # within panel + taxonomic family, exact phylogeny is already a separate check
    q=h.copy();q['block']=q.block+'|'+q.family;q=q[q.groupby('block').key.transform('size')>=2]
    if q.forest.nunique()>=3:
     for k,b,lo,hi,sf,ss in jk(q,F,outcome):co.append([lab,gl,outcome,'within_family',k,b,lo,hi,sf,ss])
   if lab in ['multi_primary','multi_effort','binary'] and outcome in ['center','width','overlap']:
    for model,cols in models.items():
     for mode in ['forest','forest_genus']:
      for f,mse,zero,n in cv(h,cols,outcome,mode,outcome=='overlap'):cvrows.append([lab,gl,outcome,model,mode,f,mse,zero,n])
pd.DataFrame(cov,columns=['dataset','group','outcome','rows','forests','species','panels','pairs']).to_csv(O/'coverage.csv',index=False)
pd.DataFrame(co,columns=['dataset','group','outcome','model','term','beta','lo','hi','se_forest','se_species']).to_csv(O/'effects.csv',index=False)
pd.DataFrame(ph,columns=['dataset','group','outcome','term','rows','forests','species','beta','lo','hi','converged']).to_csv(O/'phylo.csv',index=False)
v=pd.DataFrame(cvrows,columns=['dataset','group','outcome','model','holdout','forest','mse','zero','rows']);v.to_csv(O/'holdout.csv',index=False)
v=v[v.groupby(['dataset','group','outcome','holdout','forest']).model.transform('nunique')==len(models)]
v.groupby(['dataset','group','outcome','holdout','model']).agg(folds=('forest','nunique'),mse=('mse','mean'),zero=('zero','mean')).reset_index().to_csv(O/'summary.csv',index=False)
pd.concat(pairs,ignore_index=True).to_csv(O/'pair_overlap.csv.gz',index=False,compression={'method':'gzip','mtime':0})

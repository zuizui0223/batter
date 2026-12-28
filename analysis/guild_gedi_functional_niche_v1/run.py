from pathlib import Path
import itertools,json
import numpy as np,pandas as pd
from scipy.stats import t
O=Path(__file__).resolve().parent; R=O.parents[1]; D=R/'database/tables';F=['finger','peak','band','mass']
def read(f):return pd.read_csv(D/(f+'.csv.gz'),low_memory=False)
T=read('traits').set_index('accepted_key');S=read('species').set_index('accepted_key');B=read('trait_basis').query("trait=='digit3_over_digit5'").set_index('accepted_key').basis
U=pd.DataFrame({'finger':T.digit3_over_digit5.where(B.isin(['used in the synthesis','measured digits','one adult CT specimen'])),'peak':T.peak_frequency_khz,'band':T.call_bandwidth_khz,'mass':T.mass_g}).where(lambda x:x>0)
for v in pd.read_csv(R/'analysis/trait_completion_v1/trait_overlay.csv').query("tier=='direct' and status=='filled'").itertuples():
 if v.key in U.index and pd.isna(U.loc[v.key,v.trait]):U.loc[v.key,v.trait]=v.value
U.loc[S.family.reindex(U.index).eq('Pteropodidae'),['peak','band']]=np.nan
s=pd.read_csv(R/'analysis/niche_three_traits_v1/scaling.csv',index_col=0);U=(np.log(U)-s.mean_log)/s.sd_log
U=U.join(S[['family','genus']]).join(T.foraging_group).rename(columns={'foraging_group':'guild'})
A=read('forest_species');A=A[~A.landscape_id.isin(['Greensboro','Morro_do_Elefante'])&~A.panel.str.contains('A[+]:erasmy|A:Madre_Selva_2012',na=False)&A.value_kind.str.startswith('share')&A.method.isin(['capture','acoustic'])]
a=A.groupby(['method','landscape_id','panel','accepted_key']).agg(center=('upper_share','mean'),n=('records','sum')).reset_index().rename(columns={'landscape_id':'forest','accepted_key':'key'})
a=a[a.center.between(0,1)&(a.n>=10)].copy();a['block']=a.method+'|'+a.forest+'|'+a.panel
d=pd.read_csv(R/'analysis/niche_three_traits_v1/multilayer_profiles.csv').drop(columns=F+['family','genus'])
def spread(r):
 n=np.array(json.loads(r.counts));e=np.array(json.loads(r.efforts));p=n/e;p/=p.sum();L=len(p);z=np.linspace(0,1,L);mu=p@z;v=p@((z-mu)**2);j=min(int(np.floor(mu*(L-1)+1e-12)),L-2);vmin=max(0,(mu-z[j])*(z[j+1]-mu));den=mu*(1-mu)-vmin
 return np.clip((v-vmin)/den,0,1) if den>1e-9 else np.nan
d['spread']=[spread(r) for r in d.itertuples()]
a=a.join(U,on='key').dropna(subset=['guild']);d=d.join(U,on='key').dropna(subset=['guild'])
E=pd.read_csv(R/'analysis/gedi_layer_gap_v1/environment.csv').query("support=='primary' and eligible==True").set_index('forest')
metrics=['upper30','lower','middle','upper','pgap','trough','heterogeneity']
es=pd.read_csv(R/'analysis/gedi_layer_gap_v1/environment_scale.csv',index_col=0)
E=(E[metrics]-es.loc[metrics,'mean'])/es.loc[metrics,'sd'];assert not E.index.duplicated().any()
models={'joint':F,**{c+'_mass':[c,'mass'] for c in F[:3]}}
G=['fruit','aerial','animal_glean','nectar','omnivore','flutter','trawl','blood']
cov=[];eff=[];diag=[]
def prep(q,cols,y,mode):
 q=q.dropna(subset=cols+[y]).copy()
 while True:
  n=len(q);q=q[q.groupby('block').unit.transform('size')>=2]
  if mode=='repeat':q=q[q.groupby('unit').forest.transform('nunique')>=2]
  if len(q)==n:return q
def species(q,pair):return sorted(set(q.a)|set(q.b)) if pair else sorted(q.key.unique())
def fit(q,cols,y,mode):
 if not len(q):return None
 w=1/np.sqrt(q.groupby('forest').unit.transform('size').to_numpy())
 if mode=='repeat':
  x=q[cols].to_numpy()*w[:,None];v=q[y].to_numpy()*w
  X=np.c_[pd.get_dummies(q.block,dtype=float),pd.get_dummies(q.unit,dtype=float)]*w[:,None]
  Z=np.c_[v,x]-X@np.linalg.lstsq(X,np.c_[v,x],rcond=None)[0];v=Z[:,0];x=Z[:,1:]
 else:
  z=q[cols+[y]]-q.groupby('block')[cols+[y]].transform('mean')
  x=z[cols].to_numpy()*w[:,None];v=z[y].to_numpy()*w
 if len(q)<=len(cols) or np.linalg.matrix_rank(x,tol=1e-9)<len(cols):return None
 return np.linalg.lstsq(x,v,rcond=None)[0]
def analyze(h,ds,method,guild,spec,y,envs,mode,sub='all',pair=False):
 traits=models[spec];h=h.copy();h['unit']=h.pair if pair else h.key
 cols=([] if mode=='repeat' else traits.copy())
 for e in envs:
  for c in traits:
   k=c+'@'+e;h[k]=h[c]*h[e];cols.append(k)
 q=prep(h,cols,y,mode);nf=q.forest.nunique();sp=species(q,pair);ns=len(sp);nu=q.unit.nunique();nb=q.block.nunique()
 # repeated species gate >=10 taxa; dyad gate >=10 pairs.
 b=fit(q,cols,y,mode) if nf>=3 and ns>=10 and (not pair or nu>=10) else None
 cov.append([ds,method,guild,spec,y,'+'.join(envs) or 'none',mode,sub,len(q),nf,ns,nu,nb,b is not None,'|'.join(sorted(q.forest.unique()))])
 if b is None:return
 # fixed linear contrasts at canopy density mean/-1/+1 for total trait slopes in static one-env models.
 C=np.eye(len(cols));terms=cols.copy()
 if mode=='static' and len(envs)==1:
  for c in traits:
   for value,label in [(-1,'low'),(1,'high')]:
    row=np.zeros(len(cols));row[cols.index(c)]=1;row[cols.index(c+'@'+envs[0])]=value
    C=np.vstack([C,row]);terms.append(c+'_'+label)
 b=C@b;jks=[];ranges=[]
 for axis,ids in [('forest',q.forest.unique()),('species',sp)]:
  zs=[]
  for val in ids:
   z=q[q.forest!=val] if axis=='forest' else q[(q.a!=val)&(q.b!=val)] if pair else q[q.key!=val]
   z=prep(z,cols,y,mode);v=fit(z,cols,y,mode)
   if v is not None:zs.append(C@v)
  if len(zs)!=len(ids):jks.append(np.full(len(b),np.nan));ranges.append((np.full(len(b),np.nan),np.full(len(b),np.nan)));continue
  zz=np.array(zs);jks.append(np.sqrt((len(zz)-1)/len(zz)*((zz-zz.mean(0))**2).sum(0)));ranges.append((zz.min(0),zz.max(0)))
 se=np.maximum(*jks);df=min(nf,ns)-1;ci=t.ppf(.975,df)*se
 for k,c in enumerate(terms):
  p=2*t.sf(abs(b[k]/se[k]),df) if np.isfinite(se[k]) and se[k]>0 else np.nan
  eff.append([ds,method,guild,spec,y,'+'.join(envs) or 'none',mode,sub,c,len(q),nf,ns,nu,b[k],b[k]-ci[k],b[k]+ci[k],p,ranges[0][0][k],ranges[0][1][k],ranges[1][0][k],ranges[1][1][k]])
# Primary/secondary guild-specific forest comparisons. All DB static and GEDI matched static/within-species.
for method in ['capture','acoustic']:
 for guild in G:
  h=a[(a.method==method)&(a.guild==guild)]
  z=h.join(E,on='forest',how='inner')
  for spec in models:
   analyze(h,'binary_all',method,guild,spec,'center',[],'static')
   analyze(z,'binary_GEDI',method,guild,spec,'center',[],'static')
   for mode in ['static','repeat']:
    analyze(z,'binary_GEDI',method,guild,spec,'center',['upper30'],mode)
    # Every guild gets each pre-specified alternative on joint + available focal cohorts.
    for e in metrics[1:]:analyze(z,'binary_GEDI',method,guild,spec,'center',[e],mode)
  if method=='capture' and guild=='fruit':
   for sub,zz in [('n20',z[z.n>=20]),('no_BDFFP',z[z.forest.ne('BDFFP')]),('no_Pakitza_Pedras',z[~z.forest.isin(['Pakitza','PedrasGrandes'])])]:
    for mode in ['static','repeat']:analyze(zz,'binary_GEDI',method,guild,'joint','center',['upper30'],mode,sub)
   for e in ['lower','trough']:
    for mode in ['static','repeat']:analyze(z,'binary_GEDI',method,guild,'joint','center',['upper30',e],mode)
# Cross-guild coverage on common forests and method; only fit if both jointly adequate (static).
# Direct slope contrast on identical common forest support, not method-confounded.
for method in ['capture','acoustic']:
 h=a[a.method==method].join(E,on='forest',how='inner')
 for g1,g2 in itertools.combinations(G,2):
  x=h[h.guild==g1];y=h[h.guild==g2]
  for spec,C in models.items():
   x0=prep(x.assign(unit=x.key),C+['upper30'],'center','static');y0=prep(y.assign(unit=y.key),C+['upper30'],'center','static')
   fs=set(x0.forest)&set(y0.forest);x0=x0[x0.forest.isin(fs)];y0=y0[y0.forest.isin(fs)]
   ok=len(fs)>=3 and min(x0.key.nunique(),y0.key.nunique())>=10
   diag.append([method,g1,g2,spec,len(fs),x0.key.nunique(),y0.key.nunique(),ok])
   if ok:
    z=pd.concat([x0,y0]).copy();z['block']=z.block+'|'+z.guild
    # Separate trait and environment interaction coefficients by guild; coefficient diff g2-g1.
    cols=C+[c+'@upper30' for c in C]
    for c in C:z[c+'@upper30']=z[c]*z.upper30
    for c in cols:z[c+'_guilddiff']=z[c]*z.guild.eq(g2)
    terms=cols+[c+'_guilddiff' for c in cols]
    q=prep(z,terms,'center','static')
    b=fit(q,terms,'center','static')
    if b is not None:
     # Diagnostic contrasts, inferential intervals not claimed.
     for i,c in enumerate(terms):eff.append(['guild_contrast',method,g1+' vs '+g2,spec,'center','upper30','static','all',c,len(q),q.forest.nunique(),q.key.nunique(),q.key.nunique(),b[i],np.nan,np.nan,np.nan,np.nan,np.nan,np.nan,np.nan])
# Multi-layer center and width/conditional spread: upper30 only (secondary).
for method in ['capture','acoustic']:
 for guild in G:
  z=d[(d.method==method)&(d.guild==guild)].join(E,on='forest',how='inner')
  for ds,h in [('multi_all',z),('multi_effort',z[z.basis.isin(['db_effort','simultaneous_equal_design','published_effort'])])]:
   for spec in models:
    for y in ['center','width','spread']:
     for mode in ['static','repeat']:analyze(h,ds,method,guild,spec,y,['upper30'],mode)
# Repeated same-guild species-pair spacing, all (not restricted to family), only upper30.
rows=[]
for (method,guild,block),h in a.groupby(['method','guild','block']):
 for x,y in itertools.combinations(sorted(h.itertuples(),key=lambda q:q.key),2):
  rows.append(dict(method=method,guild=guild,forest=x.forest,block=block,pair=x.key+'|'+y.key,a=x.key,b=y.key,center=abs(x.center-y.center),**{c:abs(getattr(x,c)-getattr(y,c)) for c in F}))
p=pd.DataFrame(rows).join(E,on='forest',how='inner')
for method in ['capture','acoustic']:
 for guild in G:
  h=p[(p.method==method)&(p.guild==guild)]
  for spec in models:analyze(h,'dyad_GEDI',method,guild,spec,'center',['upper30'],'repeat',pair=True)
V=pd.DataFrame(eff,columns=['dataset','method','guild','spec','outcome','env','mode','subset','term','rows','forests','species','units','beta','lo','hi','p_approx','forest_delete_min','forest_delete_max','species_delete_min','species_delete_max'])
V['holm_primary']=np.nan
idx=V.index[(V.dataset=='binary_GEDI')&(V.method=='capture')&(V.guild=='fruit')&(V.spec=='joint')&(V.env=='upper30')&(V['mode']=='repeat')&(V.subset=='all')&V.term.isin([c+'@upper30' for c in F[:3]])&V.p_approx.notna()]
ii=V.loc[idx].sort_values('p_approx').index
if len(ii):V.loc[ii,'holm_primary']=np.minimum(1,np.maximum.accumulate(V.loc[ii,'p_approx'].to_numpy()*np.arange(3,3-len(ii),-1)))
C=pd.DataFrame(cov,columns=['dataset','method','guild','spec','outcome','env','mode','subset','rows','forests','species','units','blocks','fit_gate','forest_names'])
C.to_csv(O/'coverage.csv',index=False);V.to_csv(O/'effects.csv',index=False)
pd.DataFrame(diag,columns=['method','guild1','guild2','spec','common_forests','species1','species2','gate']).to_csv(O/'guild_contrast_gate.csv',index=False)
print(C[(C.spec=='joint')&(C.dataset=='binary_GEDI')&(C.env=='upper30')&(C.subset=='all')].to_string(index=False))
print(V[(V.dataset=='binary_GEDI')&(V.guild=='fruit')&(V.spec=='joint')&(V.env=='upper30')&(V.subset=='all')].to_string(index=False))

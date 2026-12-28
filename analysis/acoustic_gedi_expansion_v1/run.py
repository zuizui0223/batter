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
old=pd.read_csv(R/'analysis/gedi_layer_gap_v1/environment.csv')
new=pd.read_csv(O/'environment_new.csv');both=pd.concat([old,new],ignore_index=True)
# Primary and near geometry coverage; old near upper30 unavailable, so near uses common 20-30 m.
guilds=['aerial','animal_glean'];a=a[a.method=='acoustic']
# All-DB baseline and capture-independent matched trait cohorts.
for g in guilds:
 for spec in models:analyze(a[a.guild==g],'all_DB','acoustic',g,spec,'center',[],'static')
for sample,support,env in [('original','primary','upper30'),('expanded','primary','upper30'),('expanded20','primary','upper'),('near20','near','upper'),('reference_only','primary','upper30')]:
 e=(old if sample=='original' else both)
 if sample=='reference_only':e=e[~e.forest.isin(['Nouragues','Redwood_CA'])]
 e=e[(e.support==support)&e.eligible.eq(True)].set_index('forest')
 e=(e[metrics]-es.loc[metrics,'mean'])/es.loc[metrics,'sd']
 assert not e.index.duplicated().any()
 h=a.join(e,on='forest',how='inner')
 for g in guilds:
  z=h[h.guild==g]
  for spec in models:
   for mode in ['static','repeat']:analyze(z,sample,'acoustic',g,spec,'center',[env],mode)
 # Direct within-panel guild contrast (min 1 and stricter min2).
 for k in [1,2]:
  for block,z in h[h.guild.isin(guilds)].groupby('block'):
   x=z[z.guild=='aerial'];y=z[z.guild=='animal_glean']
   if min(len(x),len(y))<k:continue
   diag.append([sample,env,k,z.forest.iloc[0],block,len(x),len(y),x.center.mean()-y.center.mean(),z[env].iloc[0]])
 # Common within-forest guild coverage on identical panel supports, joint and partial.
 for spec,terms in models.items():
  z=h[h.guild.isin(guilds)].dropna(subset=terms+[env]).copy()
  groups=z.groupby('block').guild.agg(lambda v: min((v=='aerial').sum(),(v=='animal_glean').sum()))
  z=z[z.block.isin(groups[groups>=2].index)]
  x=z[z.guild=='aerial'];y=z[z.guild=='animal_glean'];ok=z.forest.nunique()>=3 and min(x.key.nunique(),y.key.nunique())>=10
  cov.append([sample,'acoustic','aerial_vs_glean',spec,'center',env,'contrast','shared_panel',len(z),z.forest.nunique(),z.key.nunique(),z.key.nunique(),z.block.nunique(),ok,'|'.join(sorted(z.forest.unique()))])
  # Conservative inferential gate; expected sparse; if passed, fit joint difference with guild block intercepts.
  if ok:
   z['block']=z.block+'|'+z.guild;z['unit']=z.key
   cols=terms+[c+'@'+env for c in terms]
   for c in terms:z[c+'@'+env]=z[c]*z[env]
   for c in cols:z[c+'_guilddiff']=z[c]*z.guild.eq('animal_glean')
   terms2=cols+[c+'_guilddiff' for c in cols];q=prep(z,terms2,'center','static');b=fit(q,terms2,'center','static')
   if b is not None:
    for i,c in enumerate(terms2):eff.append([sample,'acoustic','aerial_vs_glean',spec,'center',env,'contrast','shared_panel',c,len(q),q.forest.nunique(),q.key.nunique(),q.unit.nunique(),b[i],np.nan,np.nan,np.nan,np.nan,np.nan,np.nan,np.nan])
C=pd.DataFrame(cov,columns=['dataset','method','guild','spec','outcome','env','mode','subset','rows','forests','species','units','blocks','fit_gate','forest_names'])
V=pd.DataFrame(eff,columns=['dataset','method','guild','spec','outcome','env','mode','subset','term','rows','forests','species','units','beta','lo','hi','p_approx','forest_delete_min','forest_delete_max','species_delete_min','species_delete_max'])
C.to_csv(O/'coverage.csv',index=False);V.to_csv(O/'effects.csv',index=False)
p=pd.DataFrame(diag,columns=['sample','env','min_species_each','forest','block','aerial_species','glean_species','aerial_minus_glean','structure_z'])
r=p.groupby(['sample','env','min_species_each','forest']).agg(aerial_minus_glean=('aerial_minus_glean','mean'),structure_z=('structure_z','first'),panels=('block','nunique')).reset_index()
r.to_csv(O/'guild_forest_contrasts.csv',index=False);p.to_csv(O/'guild_panel_contrasts.csv',index=False)
if len(r):
 s=r.groupby(['sample','env','min_species_each']).agg(forests=('forest','nunique'),mean_gap=('aerial_minus_glean','mean'),positive=('aerial_minus_glean',lambda v:(v>0).sum())).reset_index();s.to_csv(O/'guild_summary.csv',index=False)
print(C[(C.spec=='joint')&(C.dataset.isin(['original','expanded']))].to_string(index=False))
print(r.to_string(index=False))

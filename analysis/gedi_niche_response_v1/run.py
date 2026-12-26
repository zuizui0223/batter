"""GEDI forest context × acoustic traits; independent forest is sampling unit."""
from pathlib import Path
import itertools,numpy as np,pandas as pd
from scipy.stats import t
O=Path(__file__).resolve().parent;DB=O.parents[1]/'database/tables';N=O.parent/'vertical_niche_v1'
F=['finger','peak','band','mass']; E=['upper30','gap','pgap','heterogeneity']
x=pd.read_csv(DB/'forest_structure.csv.gz')
g=x[x.source=='two_trait_sdm environment.csv'].pivot(index=['site','support'],columns='variable',values='value').reset_index()
g=g.rename(columns={'site':'forest','gedi gap':'gap','gedi pgap':'pgap','gedi heterogeneity':'heterogeneity','gedi d25':'upper25','gedi centroid':'centroid','gedi n':'shots'})
g=g[['forest','support','shots','gap','pgap','heterogeneity','upper25','centroid']]
d30=x[x.source=='two_trait_sdm shots.csv.gz'].set_index('site').value
g['upper30']=g.forest.map(d30).where(g.support=='primary') # no falsely matched footprint density for other support filters
prim=g[g.support=='primary'].set_index('forest')
cols=E+['upper25','centroid'];sc=prim[cols].std();mu=prim[cols].mean()
graw=g.copy();graw.to_csv(O/'environment.csv',index=False);prim[cols].corr().to_csv(O/'environment_correlation.csv')
g[cols]=(g[cols]-mu)/sc
pd.DataFrame({'mean':mu,'sd':sc}).to_csv(O/'environment_scale.csv')
# Exact forest key only. No extrapolation/absence coding.
a=pd.read_csv(N/'binary_profiles.csv');d=pd.read_csv(N/'profiles.csv')
a=a[(a.n>=10)&a.method.isin(['capture','acoustic'])].copy()
# Forest-species aggregate: use equal weights across eligible panels, not total catches.
def prep(a,group,env='primary',minimum=4,traits=F):
 z=a.copy()
 if group=='phyllo':z=z[(z.method=='capture')&(z.family=='Phyllostomidae')]
 elif group=='capture':z=z[z.method=='capture']
 elif group=='acoustic':z=z[(z.method=='acoustic')&z.insect&~z.family.isin(['Rhinolophidae','Hipposideridae'])&~z.key.isin(['pteronotus_parnellii','pteronotus_alitonus','pteronotus_rubiginosus'])]
 z=z.dropna(subset=traits+['center']);z=z[z.groupby('block').key.transform('size')>=minimum]
 z=z.groupby(['forest','method','key'],as_index=False).agg(**{c:(c,'mean') for c in traits+['center','n']},genus=('genus','first'),family=('family','first'))
 z=z.merge(g[g.support==env],on='forest',how='inner')
 z['block']=z.forest+'|'+z.method
 z=z[z.groupby('block').key.transform('size')>=minimum].reset_index(drop=True)
 return z
# Centered relative outcomes. For pair spacing, construct within-method/forest pairs from forest-level mean central position.
def pairframe(z):
 rows=[]
 for block,h in z.groupby('block'):
  for a,b in itertools.combinations(h.sort_values('key').itertuples(),2):
   r=dict(forest=a.forest,block=block,key=a.key+'|'+b.key,a=a.key,b=b.key,ga=a.genus,gb=b.genus,spacing=abs(a.center-b.center),samefamily=float(a.family==b.family))
   r.update({c:abs(getattr(a,c)-getattr(b,c)) for c in F})
   r.update({c:getattr(a,c) for c in cols})
   rows.append(r)
 return pd.DataFrame(rows)
def feature(z,terms):
 return np.column_stack([z[v].values if ':' not in v else z[v.split(':')[0]].values*z[v.split(':')[1]].values for v in terms])
def matrix(z,terms,y,fixed='forest'):
 X=feature(z,terms);Y=z[y].values
 if fixed=='two_way':
  # forest & species fixed effects, preserving all repeated tips only; no static trait main effects.
  C=np.c_[pd.get_dummies(z.block,dtype=float).values,pd.get_dummies(z.key,dtype=float).values]
  w=1/np.sqrt(z.groupby('forest').key.transform('size').values);C=C*w[:,None]
  X=X*w[:,None];Y=Y*w;X-=C@np.linalg.lstsq(C,X,rcond=None)[0];Y-=C@np.linalg.lstsq(C,Y,rcond=None)[0]
 else:
  X-=pd.DataFrame(X,index=z.index).groupby(z.block).transform('mean').values;Y=Y-z.groupby('block')[y].transform('mean').values
  w=1/np.sqrt(z.groupby('forest').key.transform('size').values);X*=w[:,None];Y*=w
 return X,Y
def fit(z,terms,y,fixed='forest'):
 if len(z)==0:return None
 X,Y=matrix(z,terms,y,fixed)
 if np.linalg.matrix_rank(X,tol=1e-9)<len(terms):return None
 b=np.linalg.lstsq(X,Y,rcond=1e-9)[0];return b,float(np.sum((Y-X@b)**2))
def jk(z,terms,y,fixed,pair=False):
 o=fit(z,terms,y,fixed)
 if o is None:return []
 b,sse=o;sets=[z.forest.unique(),sorted(set(z.a)|set(z.b)) if pair else z.key.unique()];se=[]
 for k,units in enumerate(sets):
  out=[]
  for u in units:
   q=z[z.forest!=u] if k==0 else (z[(z.a!=u)&(z.b!=u)] if pair else z[z.key!=u])
   q=q[q.groupby('block').key.transform('size')>=2]
   w=fit(q,terms,y,fixed)
   if w is None:break
   out.append(w[0])
  if len(out)!=len(units) or len(out)<3:se.append(np.full(len(terms),np.nan));continue
  v=np.array(out);se.append(np.sqrt((len(v)-1)/len(v)*((v-v.mean(0))**2).sum(0)))
 ci=t.ppf(.975,min(map(len,sets))-1)*np.maximum(*se)
 return [(c,b[j],b[j]-ci[j],b[j]+ci[j],se[0][j],se[1][j]) for j,c in enumerate(terms)]
def cv(z,model,terms,y,pair=False):
 for f in sorted(z.forest.unique()):
  va=z[z.forest==f];tr=z[z.forest!=f]
  for mode in ['forest','forest_genus']:
   q=tr.copy()
   if mode=='forest_genus':
    if pair:
     gg=set(va.ga)|set(va.gb);q=q[~q.ga.isin(gg)&~q.gb.isin(gg)]
    else:q=q[~q.genus.isin(va.genus)]
   q=q[q.groupby('block').key.transform('size')>=2]
   if q.forest.nunique()<3:continue
   o=fit(q,terms,y)
   if o is None:continue
   X,Y=matrix(va,terms,y)
   yield [model,mode,f,len(va),q.forest.nunique(),np.sum((Y-X@o[0])**2),np.sum(Y**2)]
cov=[];co=[];vv=[];design=[];results=[]
for group,minimum,support in [('capture',4,'primary'),('phyllo',4,'primary'),('capture',3,'primary'),('all',4,'primary'),('acoustic',4,'primary'),('capture',4,'near'),('capture',4,'highQ'),('capture',4,'early'),('capture',4,'tall')]:
 h=prep(a,group,support,minimum)
 name=f'{group}_n{minimum}_{support}'
 cov.append([name,len(h),h.forest.nunique(),h.key.nunique(),h.block.nunique(),h.groupby('key').forest.nunique().ge(2).sum()])
 if h.forest.nunique()<5:continue
 if name=='capture_n4_primary': h.to_csv(O/'matched_capture.csv',index=False)
 for y,z in [('center',h),('spacing',pairframe(h))]:
  pair=y=='spacing'; base=F+(['samefamily'] if pair else [])
  # Spacing is binary-derived; do not describe it as independent niche overlap/width.
  envs=E+['upper25'] if support=='primary' else ['upper25','gap','pgap','heterogeneity']
  for env in envs:
   q=z.dropna(subset=[env]).copy()
   if q.forest.nunique()<5:continue
   # Prespecified primary acoustic interaction = peak + bandwidth; wing interaction comparator; joint upper/gap only as separation sensitivity.
   models={'base':base,'peak':base+['peak:'+env],'band':base+['band:'+env],'acoustic':base+['peak:'+env,'band:'+env],'wing':base+['finger:'+env],'all':base+['peak:'+env,'band:'+env,'finger:'+env]}
   for lab,terms in models.items():
    if pair and q.samefamily.nunique()==1:terms=[c for c in terms if c!='samefamily']
    fit0=fit(q,terms,y)
    if fit0 is None:continue
    for c,b,lo,hi,sf,ss in jk(q,terms,y,'forest',pair):
     if ':' in c:co.append([name,y,env,lab,'forest',c,len(q),q.forest.nunique(),b,lo,hi,sf,ss])
    if name in ['capture_n4_primary','phyllo_n4_primary','capture_n3_primary']:
     for row in cv(q,lab,terms,y,pair):vv.append([name,y,env,*row])
    results.append([name,y,env,lab,fit0[1],len(q),q.forest.nunique()])
   if not pair and name in ['capture_n4_primary','phyllo_n4_primary','capture_n3_primary']:
    # Same species across forests; two-way FE removes species-level trait main effects entirely.
    r=q[q.groupby('key').forest.transform('nunique')>=2].copy();r=r[r.groupby('block').key.transform('size')>=2]
    terms=[c+':'+env for c in ['peak','band','finger']]
    for c,b,lo,hi,sf,ss in jk(r,terms,y,'two_way'):
     co.append([name,y,env,'all','species_forest',c,len(r),r.forest.nunique(),b,lo,hi,sf,ss])
  if name=='capture_n4_primary':
   terms=base+['peak:upper30','band:upper30','peak:gap','band:gap']
   for c,b,lo,hi,sf,ss in jk(z,terms,y,'forest',pair):
    if ':' in c:co.append([name,y,'upper30+gap','both','forest',c,len(z),z.forest.nunique(),b,lo,hi,sf,ss])
# Multilayer gate, independently of effect directions.
for case,s in [('clean',d[(d.order=='db_order')&~d.source.str.startswith('A2:bdffp_2020')]),('include_db_order',d[d.order=='db_order']),('include_swap',d[~d.source.str.startswith('A2:bdffp_2020')|(d.order=='swap_middle')])]:
 for minimum in [3,4]:
  for effort in [False,True]:
   z=s[(s.n>=10)&s.forest.isin(prim.index)].dropna(subset=F).copy()
   if effort:z=z[z.effort]
   z=z[z.groupby('block').key.transform('size')>=minimum]
   design.append([case,minimum,effort,len(z),z.forest.nunique(),z.key.nunique(),z.block.nunique(),','.join(sorted(z.forest.unique()))])
pd.DataFrame(design,columns=['case','min_species','effort_only','rows','forests','species','panels','forest_names']).to_csv(O/'multilayer_gate.csv',index=False)
pd.DataFrame(cov,columns=['sample','rows','forests','species','panels','repeated_species']).to_csv(O/'coverage.csv',index=False)
pd.DataFrame(co,columns=['sample','outcome','environment','model','fixed','term','rows','forests','beta','lo','hi','se_forest','se_species']).to_csv(O/'effects.csv',index=False)
pd.DataFrame(results,columns=['sample','outcome','environment','model','sse','rows','forests']).to_csv(O/'fits.csv',index=False)
v=pd.DataFrame(vv,columns=['sample','outcome','environment','model','holdout','forest','rows','train_forests','mse','zero']);v.to_csv(O/'holdout.csv',index=False)
# Require the same scored folds for each model, within each environment/outcome.
v=v[v.groupby(['sample','outcome','environment','holdout','forest']).model.transform('nunique')==6]
v.groupby(['sample','outcome','environment','holdout','model']).agg(folds=('forest','nunique'),mse=('mse','mean'),zero=('zero','mean')).reset_index().to_csv(O/'summary.csv',index=False)

"""Fixed count rarefaction and complete-case vs marginal predictor checks."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
O=Path(__file__).resolve().parent; DB=O.parents[1]/'database/tables';F=['finger','peak','band','mass']
d=pd.read_csv(O/'profiles.csv');a=pd.read_csv(O/'binary_profiles.csv')
d=d[(d.n>=10)&(d.order=='db_order')&~d.source.str.startswith('A2:bdffp_2020')]
def prep(h,c,y):
 h=h.dropna(subset=c+[y]);return h[h.groupby('block').key.transform('size')>=4].copy()
def fit(h,c,y):
 v=h[c+[y]]-h.groupby('block')[c+[y]].transform('mean');w=1/np.sqrt(h.groupby('forest').key.transform('size').values);X=v[c].values*w[:,None];Y=v[y].values*w
 if np.linalg.matrix_rank(X)<len(c):return None
 return np.linalg.lstsq(X,Y,rcond=None)[0]
rows=[];diagn=[]
for lab,z in [('multi',d),('binary',a[a.n>=10])]:
 for gl,h0 in [('all',z),('insect_acoustic',z[(z.method=='acoustic')&z.insect&~z.family.isin(['Rhinolophidae','Hipposideridae'])&~z.key.isin(['pteronotus_parnellii','pteronotus_alitonus','pteronotus_rubiginosus'])]),('phyllo_capture',z[(z.method=='capture')&(z.family=='Phyllostomidae')])]:
  joint=prep(h0,F,'center')
  if joint.key.nunique()>len(F):
   vals=joint.drop_duplicates('key')[F].corr()
   for c in F:
    others=[o for o in F if o!=c];v=vals.loc[c,others].values
    try:vif=1/(1-v@np.linalg.solve(vals.loc[others,others],v))
    except np.linalg.LinAlgError:vif=np.nan
    diagn.append([lab,gl,c,vif])
  for c in F[:-1]:
   for subset,h in [('available',prep(h0,[c,'mass'],'center')),('joint_matched',joint)]:
    if h.forest.nunique()<3 or len(h)<8:continue
    cols=[c,'mass'];bb=fit(h,cols,'center')
    if bb is None:continue
    se=[]
    for dim in ['forest','key']:
     v=[fit(h[h[dim]!=u],cols,'center') for u in h[dim].unique()]
     if any(i is None for i in v):se.append(np.nan);continue
     v=np.array(v)[:,0];se.append(np.sqrt((len(v)-1)/len(v)*((v-v.mean())**2).sum()))
    ci=t.ppf(.975,min(h.key.nunique(),h.forest.nunique())-1)*np.maximum(*se)
    rows.append([lab,gl,subset,c,len(h),h.forest.nunique(),h.key.nunique(),bb[0],bb[0]-ci,bb[0]+ci])
pd.DataFrame(rows,columns=['dataset','group','subset','term','rows','forests','species','beta','lo','hi']).to_csv(O/'marginal_sensitivity.csv',index=False)
pd.DataFrame(diagn,columns=['dataset','group','term','vif_species']).to_csv(O/'collinearity.csv',index=False)
# Rarefy *raw observed counts* to ten records (without replacement); effort correction after draw.
# Only integer counts, fixed eligible complete-case cohort. This diagnoses count sensitivity only.
L=pd.read_csv(DB/'layer_records.csv.gz',low_memory=False);L=L[(L.primary_representation==1)&(L.n_layers>=3)&L.accepted_key.notna()]
lookup={k:g.sort_values('layer_rank') for k,g in L.groupby(['method','landscape_id','source_id','panel','accepted_key'])}
h=prep(d,F,'center');keep=[];count=[];eff=[]
for j,r in h.iterrows():
 g=lookup.get((r.method,r.forest,r.source,r.panel,r.key));v=g['count'].values
 if np.any(v!=np.rint(v)):continue
 keep.append(j);count.append(v.astype(int));eff.append(g.effort.values if r.effort else np.ones(len(v)))
h=h.loc[keep].reset_index(drop=True);rng=np.random.default_rng(20261226);res=[]
for it in range(300):
 z=h.copy();v=[]
 for n,e in zip(count,eff):
  q=rng.multivariate_hypergeometric(n,10)/e;q=q/q.sum();x=np.linspace(0,1,len(q));mu=q@x;v.append([mu,np.sqrt(q@((x-mu)**2))])
 z[['center','width']]=np.array(v)
 for y in ['center','width']:
  b=fit(z,F,y)
  if b is not None:
   for c,beta in zip(F,b):res.append([it,y,c,beta])
r=pd.DataFrame(res,columns=['replicate','outcome','term','beta'])
r.groupby(['outcome','term']).beta.agg(median='median',q025=lambda x:x.quantile(.025),q975=lambda x:x.quantile(.975),positive=lambda x:(x>0).mean()).reset_index().assign(rows=len(h),forests=h.forest.nunique(),species=h.key.nunique()).to_csv(O/'rarefaction.csv',index=False)

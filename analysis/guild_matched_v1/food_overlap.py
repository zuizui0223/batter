"""Secondary overlap/spacing diagnostic; not a causal competition test."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
O=Path(__file__).resolve().parent;DB=O.parents[1]/'database/tables'
q=pd.read_csv(O/'pairs.csv');q=q[(q.guild=='fruit')&(q.ns_a>=3)&(q.ns_b>=3)].copy()
q['bin_jaccard']=q.same_plant_bin/(q.ns_a+q.ns_b-q.same_plant_bin)
q['log_min']=np.log(q[['ns_a','ns_b']].min(axis=1));q['log_max']=np.log(q[['ns_a','ns_b']].max(axis=1))
for z in ['ratio','fa','mass','rank','y']:q['abs_'+z]=abs(q[z])
q['samegen']=q.samegen.astype(float)
terms=['bin_jaccard','abs_ratio','abs_fa','abs_mass','log_min','log_max','samegen']
def fit(h,terms,y):
 v=h[terms+[y]].groupby(h.forest).transform(lambda a:a-a.mean());w=1/np.sqrt(h.groupby('forest').a.transform('size').values);X=v[terms].values*w[:,None];Y=v[y].values*w
 if np.linalg.matrix_rank(X)<len(terms):return None
 return np.linalg.lstsq(X,Y,rcond=None)[0]
r=[]
for outcome in ['abs_rank','abs_y']:
 for model,cols in [('overlap_only',['bin_jaccard']),('adjusted',terms)]:
  b=fit(q,cols,outcome); se=[]
  for units,kind in [(sorted(q.forest.unique()),'forest'),(sorted(set(q.a)|set(q.b)),'species')]:
   z=[]
   for u in units:
    h=q[q.forest!=u] if kind=='forest' else q[(q.a!=u)&(q.b!=u)]
    z.append(fit(h,cols,outcome))
   if any(a is None for a in z):se.append(np.full(len(cols),np.nan));continue
   z=np.array(z);se.append(np.sqrt((len(z)-1)/len(z)*((z-z.mean(0))**2).sum(0)))
  ci=t.ppf(.975,min(q.forest.nunique(),len(set(q.a)|set(q.b)))-1)*np.maximum(*se)
  for i,z in enumerate(cols):r.append([outcome,model,z,b[i],b[i]-ci[i],b[i]+ci[i],len(q),q.forest.nunique(),len(set(q.a)|set(q.b))])
pd.DataFrame(r,columns=['outcome','model','term','beta','lo','hi','pair_rows','forests','species']).to_csv(O/'overlap_effects.csv',index=False)
# Only explicit matching locality names (no geography inferred).
f=pd.read_csv(DB/'food_links.csv.gz',low_memory=False);f=f[(f.food_kind=='plant')&f.food.notna()];f['bin']=f.food.str.strip().str.extract(r'^([A-Z][a-z]+ [a-z][a-z-]+)(?:\s|$)')[0];f=f[f.bin.notna()&~f.bin.str.split().str[1].isin(['sp','spp','cf','aff','indet','unknown'])]
allpairs=pd.read_csv(O/'pairs.csv').query("guild=='fruit'");rr=[]
for forest,loc in {'BCI':'Barro Colorado Island','Rio_Itaya':'Itaya, Peru','SaltoMorato':'Salto Morato'}.items():
 d=f[f.locality==loc].groupby('accepted_key').bin.agg(set).to_dict()
 for z in allpairs[allpairs.forest==forest].itertuples():
  if z.a not in d or z.b not in d:continue
  a,b=d[z.a],d[z.b]; rr.append([forest,loc,z.a,z.b,len(a),len(b),len(a&b),len(a&b)/len(a|b),z.rank,z.y,z.ratio])
pd.DataFrame(rr,columns=['forest','food_locality','a','b','n_a','n_b','shared','jaccard','rank_difference','upper_share_difference','ratio_difference']).to_csv(O/'local_food_pairs.csv',index=False)
# Zero-separation forecast on exactly the same scorable common-model folds.
p=pd.read_csv(O/'pairs.csv')
fruit=p[p.guild=='fruit']
panels={'same_guild':p,'fruit':fruit,'nonfruit':p[p.guild!='fruit'],'same_guild_same_genus':p[p.samegen],'same_guild_diet_l1_le20':p[p.diet_l1<=20],'fruit_shared_genus':fruit[(fruit.ng_a>=3)&(fruit.ng_b>=3)&(fruit.same_plant_genus>=1)],'fruit_shared_binomial':fruit[(fruit.ns_a>=3)&(fruit.ns_b>=3)&(fruit.same_plant_bin>=1)],'fruit_same_study_locality':fruit[fruit.same_study_locality_bin>=1],'fruit_both_documented':fruit[(fruit.ng_a>=3)&(fruit.ng_b>=3)]}
v=pd.read_csv(O/'holdout.csv');v=v[v.groupby(['panel','holdout','forest']).model.transform('nunique')==4];out=[]
for (label,mode),z in v.groupby(['panel','holdout']):
 a=panels[label]; xx=a[a.forest.isin(z.forest.unique())]; out.append([label,mode,xx.forest.nunique(),xx.assign(sq=xx['rank']**2).groupby('forest').sq.mean().mean()])
pd.DataFrame(out,columns=['panel','holdout','folds','zero_mse']).to_csv(O/'null_holdout.csv',index=False)

"""Post hoc diagnostic of family shared-food signal: genus distinction, pair weighting, and source-locality overlap."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
O=Path(__file__).resolve().parent;R=O.parents[1]
F=['finger','peak','band','mass']
p=pd.read_csv(O/'pairs.csv')
p=p[(p.method=='capture')&p.same_food&p.guild.eq('fruit')&p.family.eq('Phyllostomidae')].dropna(subset=F).copy()
food=pd.read_csv(R/'database/tables/food_links.csv.gz',low_memory=False)
food=food[food.food_kind.str.startswith('plant',na=False)&food.study.notna()&food.locality.notna()].copy()
food['label']=food.food.fillna('').str.strip().str.lower()
food=food[food.label.str.fullmatch(r'[a-z]+ [a-z][a-z-]+')&~food.label.str.endswith((' sp',' spp',' indet',' unidentified',' unknown',' cf',' aff'))]
food['local_label']=list(zip(food.study,food.locality,food.label))
fl=food.groupby('accepted_key').local_label.agg(set).to_dict()
p['shared_study_locality']=[bool(fl.get(a,set())&fl.get(b,set())) for a,b in zip(p.a,p.b)]
def fit(q,weight):
 if not len(q):return None
 x=q[F].to_numpy();y=q.center.to_numpy();w=1/np.sqrt(q.groupby(weight).center.transform('size').to_numpy())
 if np.linalg.matrix_rank(x*w[:,None],tol=1e-9)<len(F):return None
 return np.linalg.lstsq(x*w[:,None],y*w,rcond=None)[0]
def summarize(q,name,weight):
 n=q.forest.nunique();s=sorted(set(q.a)|set(q.b));b=fit(q,weight)
 if b is None or n<3 or len(s)<10:return [[name,weight,n,len(s),q.pair.nunique(),len(q),c,np.nan,np.nan,np.nan] for c in F]
 ses=[]
 for axis,ids in [('forest',q.forest.unique()),('species',s)]:
  z=[]
  for a in ids:
   h=q[q.forest!=a] if axis=='forest' else q[(q.a!=a)&(q.b!=a)]
   v=fit(h,weight)
   if v is not None:z.append(v)
  if len(z)!=len(ids):ses.append(np.full(len(F),np.nan));continue
  z=np.array(z);ses.append(np.sqrt((len(z)-1)/len(z)*((z-z.mean(0))**2).sum(0)))
 ci=t.ppf(.975,min(n,len(s))-1)*np.maximum(*ses)
 return [[name,weight,n,len(s),q.pair.nunique(),len(q),c,b[i],b[i]-ci[i],b[i]+ci[i]] for i,c in enumerate(F)]
out=[]
for label,q in [('fruit_only',p),('congeneric',p[p.congeneric]),('different_genus',p[~p.congeneric]),('shared_study_locality',p[p.shared_study_locality])]:
 for w in ['forest','pair']:out+=summarize(q,label,w)
d=pd.DataFrame(out,columns=['sample','weight','forests','species','pairs','rows','term','beta','lo','hi']);d.to_csv(O/'posthoc.csv',index=False)
print(d[d.term=='finger'].to_string(index=False))

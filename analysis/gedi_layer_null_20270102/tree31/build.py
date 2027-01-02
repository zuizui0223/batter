from pathlib import Path
import numpy as np,pandas as pd,sys
from scipy.spatial.distance import pdist
root=Path(sys.argv[1])
d=pd.read_csv(root/'analysis/hidden_floors_v1/results/rows.csv').rename(columns={'up':'q'}).assign(method='net')
r=pd.read_csv(root/'analysis/sound_floors_v1/results/recordings.csv').rename(columns={'region':'forest','y':'q'}).assign(method='mic')
r=r[r.forest!='Belarus']
e=pd.read_csv('../../paired_vertical_20270101/current.csv').query("forest=='Belarus_E1'").rename(columns={'bat':'key','upper_share':'q'}).assign(method='mic')
a=pd.concat([q[['forest','key','q','method']] for q in [d,r,e]]).replace({'forest':{'Sibulan':'Polillo_Sibulan'}})
sites=pd.read_csv('../inputs/sites.csv')
a=a[a.forest.isin(sites.forest)].copy()
assert not a.duplicated(['forest','method','key']).any() and a.q.between(0,1).all()
t=pd.read_csv(root/'database/tables/traits.csv.gz').set_index('accepted_key')
cols=['digit3_over_digit5','peak_frequency_khz','call_duration_ms']
x=np.log(t[cols].where(t[cols]>0)).reindex(a.key.unique())
x=(x-x.mean())/x.std()
z=np.load(root/'analysis/split_and_shape_v1/inputs/phylo_cor_1097.npz')
C=z['cor'];C=pd.DataFrame(66.5*(1-C)/(1-C.min()),index=z['accepted_key'],columns=z['accepted_key'])
out=[]
for (f,m),g in a.groupby(['forest','method']):
 def gap(h):return pdist(h[['q']]).mean()
 row=dict(forest=f,mic=int(m=='mic'),n=len(g),sep=gap(g))
 for name,co in [('wing',cols[:1]),('sound',cols[1:]),('both',cols),('phy',[])]:
  h=g[g.key.isin(x[co].dropna().index)]
  if name in ['phy','both']:h=h[h.key.isin(C.index)]
  row['n_'+name]=len(h)
  if len(h)<3:continue
  row['sep_'+name]=gap(h)
  if name in ['phy','both']:
   v=C.loc[h.key,h.key].values;row['age_'+name]=v[np.triu_indices(len(v),1)].mean()
  for axis,j in [('wing',cols[:1]),('sound',cols[1:])]:
   if name in [axis,'both']:
    row[axis+'_'+name]=pdist(x.loc[h.key,j]).mean()/np.sqrt(len(j))*(1-1/len(h))
 out.append(row)
b=pd.DataFrame(out);b.to_csv('panels.csv',index=False)
print(b[['forest','n','n_both','n_phy']].to_string(index=False))
print(a.key.nunique(),len(a),len(b),b.forest.nunique())

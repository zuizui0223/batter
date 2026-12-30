import pandas as pd,numpy as np
a=pd.read_csv('membership.csv.gz').query("minimum==1")
d=a[a.panel=='GIFT'].copy()
rows=[]
def fit(z,tag,subset):
 z=z[z.groupby('forest').bat.transform('size')>=3]
 if z.bat.nunique()<4:return
 w=1/np.sqrt(z.groupby('forest').bat.transform('size').values)
 X=np.c_[pd.get_dummies(z.forest,dtype=float),z.logM]*w[:,None]
 V=z[['logD','y','upper_share']].values*w[:,None]
 V-=X@np.linalg.lstsq(X,V,rcond=None)[0];R=np.corrcoef(V.T)
 rows.append([tag,subset,z.forest.nunique(),z.bat.nunique(),len(z),R[0,1],R[1,2],R[0,2]])
fit(d,'full','all')
for key in ['genus','bat','forest']:
 for name in d[key].unique():fit(d[d[key]!=name],key,name)
for panel in ['Tallo','NeoBat_tree','guild4']:
 z=d.merge(a[a.panel==panel][['forest','bat','y']].rename(columns={'y':'other'}),on=['forest','bat'])
 fit(z,'matched_'+panel,'GIFT');z['y']=z.other;fit(z,'matched_'+panel,panel)
q=pd.DataFrame(rows,columns='test omit forests bats rows digit_height height_use digit_use'.split());q.to_csv('sensitivity.csv',index=False)
print(q[q.test.str.startswith('matched')].round(3).to_string(index=False))
print(q.groupby('test')[['digit_height','height_use','digit_use']].agg(['min','max']).round(3))
l=pd.read_csv('../../database/tables/food_links.csv.gz');l=l[l.layer.notna()&l.source.eq('doi:10.1002/oik.11609')].copy()
l['pg']=l.food.str.split('_').str[0].str.lower()
l=l.merge(pd.read_csv('amana_supply.csv')[['pg','layer']].drop_duplicates().rename(columns={'layer':'fruit_group'}))
l['canopy_group']=l['count']*(l.fruit_group=='high')
l=l.groupby(['accepted_key','layer'])[['count','canopy_group']].sum().reset_index()
l.to_csv('salto_diet.csv',index=False)
print(l.groupby('layer')[['count','canopy_group']].sum())
f=pd.read_csv('fig_crops.csv').query("valid_count")
z=[]
for k in [5,10,15,20,25,30]:
 for col in ['mean_count','ripe_index']:
  z.append([k,col,(f.min_m>=k).sum(),(f.max_m>=k).sum(),f.loc[f.min_m>=k,col].sum()/f[col].sum(),f.loc[f.max_m>=k,col].sum()/f[col].sum()])
pd.DataFrame(z,columns='threshold_m weight definitely_above possible_above lower_share upper_share'.split()).to_csv('fig_bounds.csv',index=False)

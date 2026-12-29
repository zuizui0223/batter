import pandas as pd,numpy as np,itertools
from pathlib import Path
V=Path('../forest31_stage_v7')
x=pd.read_csv(V/'expanded.csv')
x['n']=x.count_lower+x.count_upper
p=pd.read_csv(V/'congener_pairs.csv').query("threshold==0").copy()
for col in ['left','right']:
 p=p.merge(x[['forest','bat','n','count_upper']].rename(columns={'bat':col,'n':col+'_n','count_upper':col+'_k'}),validate='m:1')
p['min_n']=p[['left_n','right_n']].min(axis=1)
p['smooth']=abs((p.left_k+.5)/(p.left_n+1)-(p.right_k+.5)/(p.right_n+1))
def fit(z,y='upper_gap'):
 b=z.forest+'_'+z.genus;z=z[b.map(b.value_counts())>1];b=z.forest+'_'+z.genus
 wt=1/np.sqrt(b.map(b.value_counts()).values)
 C=np.c_[pd.get_dummies(b,dtype=float),z.mass_g_gap,z.peak_frequency_khz_gap]*wt[:,None]
 if len(z)-np.linalg.matrix_rank(C)<2:return [len(z),b.nunique(),np.nan]
 R=(np.eye(len(wt))-C@np.linalg.pinv(C))*wt[None,:]
 return [len(z),b.nunique(),np.corrcoef(R@z[y].values,R@z.aspect_ratio_gap.values)[0,1]]
thy=p[p.forest.eq('Thayatal')&p.genus.eq('myotis')]
res=[]
for y in ['upper_gap','smooth']:
 for n in [5,8,10,15,20,30]:
  z=p[p.min_n>=n];res.append([y,'minimum',str(n),*fit(z,y)])
 for bat in sorted(set(thy.left)|set(thy.right)):
  flag=(p.left==bat)|(p.right==bat)
  for label,mask in [('local',flag & p.forest.eq('Thayatal')),('global',flag)]:
   res.append([y,label,bat,*fit(p[~mask],y)])
 for i,row in thy.iterrows():
  res.append([y,'pair',row.left+' '+row.right,*fit(p.drop(i),y)])
out=pd.DataFrame(res,columns=['response','test','item','pairs','blocks','partial_r'])
assert abs(out.iloc[0].partial_r-.215217635)<1e-7
out.to_csv('influence.csv',index=False)
# All two-forest or more repeated pairs: pool per pair once.
r=p[p.genus=='myotis'].copy()
r=r[r.groupby(['left','right']).forest.transform('size')>1]
r.to_csv('repeat.csv',index=False)
t=r.groupby(['left','right']).upper_gap.agg(['size','min','max','mean']);t['range']=t['max']-t['min'];t.to_csv('repeated_pairs.csv')
print(t.to_string());print(out.head(16).to_string(index=False));print(out.iloc[16:26].sort_values('partial_r').head(2))
names=sorted(set(thy.left)|set(thy.right))
z=x[x.bat.isin(names)&x.forest.isin(['Aargau','Thayatal'])].copy()
assert len(z)==10
z['smooth']=(z.count_upper+.5)/(z.n+1)
diet=pd.read_csv(V/'diet_union.csv.gz').groupby('bat').size_rank.agg(['size','mean'])
z=z.join(diet,on='bat')
z[['forest','bat','n','count_upper','upper_share','smooth','size','mean','aspect_ratio','mass_g','peak_frequency_khz']].to_csv('matched.csv',index=False)
u=z[z.forest=='Aargau'].set_index('bat').loc[names]
v=z[z.forest=='Thayatal'].set_index('bat').loc[names]
indices=np.array(list(itertools.permutations(range(5))))
i,j=np.triu_indices(5,1)
def gap(x):return abs(x[...,i]-x[...,j])
def corr(x,y):
 x=x-x.mean();y=y-y.mean(axis=-1,keepdims=True)
 return (y@x)/(np.linalg.norm(x)*np.linalg.norm(y,axis=-1))
def stat(label,y,t):
 R=corr(y,t[indices] if len(y)==5 else gap(t[indices]))
 results.append([label,R[0],np.mean(abs(R)>=abs(R[0])-1e-9)])
results=[]
for m in ['upper_share','smooth']:
 a=u[m].values;b=v[m].values
 stat(m+'_correspondence',a,b)
 stat(m+'_gap_correspondence',gap(a),b)
 for k in ['aspect_ratio','peak_frequency_khz','mass_g','mean']:
  h=u[k].values if k=='mean' else np.log(u[k].values)
  for label,target in [('Aargau',gap(a)),('Thayatal',gap(b)),('average',(gap(a)+gap(b))/2),('change',gap(b)-gap(a))]:
   stat(m+'_'+label+'_'+k,target,h)
pd.DataFrame(results,columns=['test','r','exact_p']).to_csv('matched_tests.csv',index=False)
sensitivity=[]
for omit in [None]+names:
 U=u.drop(index=[omit] if omit else []);W=v.loc[U.index]
 i,j=np.triu_indices(len(U),1)
 for m in ['upper_share','smooth']:
  dy=gap(W[m].values)-gap(U[m].values)
  for k in ['aspect_ratio','peak_frequency_khz','mean']:
   t=U[k].values if k=='mean' else np.log(U[k].values)
   sensitivity.append([omit or 'none',m,k,len(U),corr(dy,gap(t))])
pd.DataFrame(sensitivity,columns='omit response predictor n r'.split()).to_csv('matched_delete.csv',index=False)

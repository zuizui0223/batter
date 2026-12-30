import numpy as np,pandas as pd,itertools
r=np.load('../sonar_climate_v1/ranges.npz')
s=pd.read_csv('../prey_sonar_v1/species.csv',index_col=0).loc[r['keys']].join(pd.read_csv('panel.csv',index_col=0)[['ratio','III','V','FA']])
z=pd.read_csv('../large_prey_sonar_v1/life.csv');u=pd.read_csv('../large_prey_sonar_v1/uk.csv')
rain=pd.read_csv('../eco_sonar_v1/cells.csv.gz').rain
eco=pd.read_csv('../eco_sonar_v1/legend.csv')
pt=np.load('../eco_sonar_v1/points.npz')['ids']
rng=np.random.default_rng(34);out=[]
for label,h in [('Lifeplan',z.dropna(subset=['cell']).copy()),('UK_n',u.copy()),('UK_mg',u.copy())]:
 h['scarcity']=-np.log(h.daily if label=='Lifeplan' else h[label[3:]+'20']/h.SPERIOD_D)
 v=h.groupby('cell')[['scarcity','cover3']].mean()
 sel=(s.diet_invertebrate_pct>=90)&s.diet_primary&s.ratio.notna()
 m=r['mask'][sel.values][:,v.index.astype(int)].T.astype(float)
 ok=m.sum(1)>=3;v=v[ok];m=m[ok];cell=v.index.astype(int);use=m.sum(0)>0;m=m[:,use];m/=m.sum(1)[:,None];t=s[sel][use]
 print(label,len(cell),len(t))
 if len(cell)<6:continue
 def scale(x):return (x-x.mean())/x.std()
 a=scale(v.scarcity.values);b=scale(-v.cover3.values)
 X=np.c_[np.ones(len(a)),a,b]
 if label=='Lifeplan':
  realm=[]
  for row in pt[cell]:
   R=eco.REALM.iloc[row[row>=0]].dropna()
   realm.append(R.mode().iloc[0] if len(R) else 'other')
  X=np.c_[X,pd.get_dummies(pd.Series(realm),drop_first=True,dtype=float),scale(abs(r['lat'][cell])),scale(rain.values[cell])]
 X=np.c_[X,scale(a*b)];A=np.linalg.pinv(X)[-1]@m
 gs=t.groupby(t.index.str.split('_').str[0]).indices
 perm=np.tile(np.arange(len(t)),(4999,1))
 for ix in gs.values():perm[:,ix]=ix[np.argsort(rng.random((len(perm),len(ix))),axis=1)]
 for trait in ['voice_low','ratio','III','V']:
  y=t[trait].values;C=np.c_[np.ones(len(t)),t.mass,t.FA]
  y=y-C@np.linalg.pinv(C)@y
  b=A@y;n=perm.shape[0];null=y[perm]@A;mu=null.mean()
  out.append([label,len(t),len(cell),trait,b,mu,(1+sum(abs(null-mu)>=abs(b-mu)-1e-10))/(n+1)])
a=pd.DataFrame(out,columns='panel species cells trait interaction expected p'.split());a.to_csv('resource.csv',index=False);print(a)

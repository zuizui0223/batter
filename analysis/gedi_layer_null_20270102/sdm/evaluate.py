import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from scipy.optimize import isotonic_regression
from scipy.stats import spearmanr
from scipy.special import expit,logit
from itertools import combinations
r=pd.read_csv('../../paired_vertical_20270101/current.csv')
db=pd.read_csv('../inputs/traits.csv').set_index('accepted_key')
t=r.drop_duplicates('bat').set_index('bat').join(db)
t['echo']=.1715*np.exp(t.long_call);t['fruit']=t.diet_fruit_pct.fillna(0)/100
t['guild']=t.foraging_group.fillna('unknown')
cols=['ratio','mass','lower_call','long_call','echo','fruit']
T=t[cols]
Z=((T-T.mean())/T.std()).values
D=[cdist(Z[:,2:4],Z[:,2:4])/np.sqrt(2),cdist(Z[:,0:1],Z[:,0:1])]
F=pd.read_csv('../geo/null_profiles.csv').query("metric=='adj' and radius==5").set_index('f')[['amount','excess']]
F['food']=pd.read_csv('../inputs/environment.csv').groupby('cluster').resource15.first()
F=F.dropna()
C=pd.read_csv('../inputs/climate.csv').rename(columns={'bat_key':'bat'}).query('range_map_label==1 and climate_score>0')
sites=pd.read_csv('../inputs/sites.csv').set_index('forest')
groups={(f,m):d for (f,m),d in r.groupby(['cluster','method']) if f in F.index and len(d)>=5}
assert all(not v.bat.duplicated().any() for v in groups.values())
def idx(x):return t.index.get_indexer(x)
def fd(i,q,h):
 u=h*q;l=h*(1-q)
 u=u/u.sum();l=l/l.sum()
 return np.array([u@M[np.ix_(i,i)]@u-l@M[np.ix_(i,i)]@l for M in D])
def ridge(x,y,w,pen=.15):
 w=w/w.sum();mu=w@x;sd=np.maximum(np.sqrt(w@((x-mu)**2)),1e-6)
 X=(x-mu)/sd
 b=np.linalg.solve(X.T@(w[:,None]*X)+pen*np.eye(X.shape[1]),X.T@(w*y))
 return lambda a:(a-mu)/sd@b+w@y
def center(x):return x-x.mean(axis=0)
def fit(omit,history=False):
 tr={k:d for k,d in groups.items() if k[0] not in omit}
 ff=F.drop(index=list(omit));env=(F-ff.mean())/ff.std()
 ref=T.loc[pd.concat(tr.values()).bat.unique()]
 z=((T-ref.mean())/ref.std()).values
 def rankx(i):
  return np.c_[z[i,:2],pd.get_dummies(t.guild,dtype=float).values[i],z[i,2:4]] if history else z[i,:2]
 def frame(f,m,i):
  a,b=np.triu_indices(len(i),1)
  dif=np.abs(z[i[a]]-z[i[b]])
  A,J,R=env.loc[f]
  fr=t.fruit.values[i];w=fr[a]*fr[b]
  same=(t.guild.values[i[a]]==t.guild.values[i[b]]).astype(float)
  e=dif[:,4];l=dif[:,2]
  x=np.c_[np.repeat(float(m=='capture'),len(a)),dif[:,:2],same,l,e,A+0*e,A*e,A*dif[:,0],w,w*R,R*dif[:,5],J+0*e,J*e,J*l,J*w*e]
  return a,b,x
 X=[];Y=[];W=[];G=[];H=[];U=[];means=[]
 for (f,m),d in tr.items():
  i=idx(d.bat);o=d.upper_share.values;y=logit(.025+.95*o)
  X.extend(center(rankx(i)));Y.extend(center(y));W.extend([1/len(i)]*len(i))
  a,b,x=frame(f,m,i);G.extend(x);H.extend(abs(o[a]-o[b]));U.extend([1/len(a)]*len(a))
  means.append([m=='capture',t.fruit.values[i].mean()*env.loc[f,'food'],o.mean()])
 rank=ridge(np.array(X),np.array(Y),np.array(W))
 G=np.array(G);fits={k:ridge(G[:,:k],np.array(H),np.array(U)) for k in [4,9,12,16]}
 means=np.array(means);mid=ridge(means[:,:2],means[:,2],np.ones(len(means)))
 def pred(f,m,i,h):
  score=rank(rankx(i))
  base=means[means[:,0]==(m=='capture'),2].mean()
  goal=np.clip(mid(np.array([m=='capture',np.average(t.fruit.values[i],weights=h)*env.loc[f,'food']])),.1,.9)
  out={'wing':expit(logit(base)+score)}
  a,b,x=frame(f,m,i);order=np.argsort(score);direction=np.sign(score[a]-score[b])
  for name,k in zip(['spacing','sound_amount','food','integrated'],fits):
   gap=np.clip(fits[k](x[:,:k]),0,1)*direction
   delta=(np.bincount(a,gap,minlength=len(i))-np.bincount(b,gap,minlength=len(i)))/len(i)
   delta[order]=isotonic_regression(delta[order]).x
   out[name]=np.clip((base if k<12 else goal)+delta-np.average(delta,weights=h),.01,.99)
  out['flat']=np.repeat(base,len(i))
  return out
 return pred
def pools(f,m,omit):
 train=r[(~r.cluster.isin(omit))&(r.method==m)]
 a=C[(C.forest==f)&C.bat.isin(train.bat)]
 assert not a.bat.duplicated().any()
 ids=idx(a.bat);h=a.climate_score.values
 tr=train[train.cluster.isin(sites.dropna(subset=["lat","lon"]).index)]
 M=pd.crosstab(tr.cluster,tr.bat).reindex(columns=a.bat,fill_value=0)
 xa,ya=np.deg2rad(sites.loc[f,['lat','lon']].astype(float))
 xb,yb=np.deg2rad(sites.loc[M.index,['lat','lon']].values).T
 km=12742*np.arcsin(np.sqrt(np.sin((xb-xa)/2)**2+np.cos(xa)*np.cos(xb)*np.sin((yb-ya)/2)**2))
 geo=np.exp(-km/1000)@M.values
 assert np.isfinite(geo).all()
 incidence=train.groupby('bat').cluster.nunique().reindex(a.bat).values
 common=np.isin(ids,idx(groups[f,m].bat))
 return {'shared':(ids[common],np.ones(sum(common))),'incidence':(ids,h*incidence),'sdm':(ids,h),'regional':(ids,h*(.05+geo)),'range':(ids,np.ones(len(ids)))}
records=[];preds=[];reversals=[]
def evaluate(f,m,omit,predict,save):
 d=groups[f,m];obs=d.set_index('bat').upper_share;i=idx(obs.index);o=obs.values
 target=fd(i,o,np.ones(len(i)));res={}
 opts=pools(f,m,omit);opts['known']=(i,np.ones(len(i)))
 for policy,(j,h) in opts.items():
  if len(j)<2:continue
  truth=obs.reindex(t.index[j]).values;ok=np.isfinite(truth)
  a,b=np.triu_indices(ok.sum(),1);dy=truth[ok][a]-truth[ok][b]
  for model,q in predict(f,m,j,h).items():
   v=fd(j,q,h);assert np.isfinite(v).all()
   res[policy,model]=(target,v)
   if not save:continue
   dq=q[ok][a]-q[ok][b];mask=abs(dy)>1e-9
   rank=np.mean(.5+.5*np.sign(dq[mask]*dy[mask])) if mask.any() else np.nan
   for k,l in enumerate(['sensory','motor']):
    records.append([f,m,policy,model,l,len(i),len(j),ok.sum(),rank,np.mean(abs(abs(dq)-abs(dy))) if len(dy) else np.nan,np.mean(abs(dq)) if len(dy) else np.nan,np.mean(abs(dy)) if len(dy) else np.nan,target[k],v[k],abs(v[k]-target[k]),float(v[k]*target[k]>0)])
   if model in ['wing','integrated']:
    preds.extend([[f,m,policy,model,t.index[l],w,s,w*s,w*(1-s),y] for l,w,s,y in zip(j,h,q,truth)])
 return res
if __name__=='__main__':
 for f in F.index:
  fit1=fit([f])
  for ff,m in groups:
   if ff==f:evaluate(f,m,[f],fit1,True)
 for f,g in combinations(F.index,2):
  methods=[m for m in ['acoustic','capture'] if (f,m) in groups and (g,m) in groups]
  if not methods:continue
  pr=fit([f,g])
  for m in methods:
   u,v=[evaluate(s,m,[f,g],pr,False) for s in [f,g]]
   for key in u.keys()&v.keys():
    for k,l in enumerate(['sensory','motor']):
     x,y=u[key][0][k],v[key][0][k];a,b=u[key][1][k],v[key][1][k]
     reversals.append([f,g,m,*key,l,x*y<0,a*b<0,x*a>0 and y*b>0])
 R=pd.DataFrame(records,columns='forest method pool model fd observed candidates overlap rank gap_mae gap_pred gap_obs truth estimate mae hit'.split())
 R.to_csv('folds.csv',index=False)
 pd.DataFrame(preds,columns='forest method pool model species H q upper lower observed_share'.split()).to_csv('scores.csv',index=False)
 V=pd.DataFrame(reversals,columns='f g method pool model fd reversed predicted both'.split()).sort_values(['f','g','pool','model','fd'])
 V.to_csv('reversals.csv',index=False)
 results=[]
 for key,d in R.groupby(['pool','model','fd']):
  h=d.groupby('forest').mean(numeric_only=True)
  v=V[(V.pool==key[0])&(V.model==key[1])&(V.fd==key[2])]
  results.append([*key,len(h),len(d),h['rank'].mean(),h.gap_mae.mean(),h.gap_pred.mean(),h.gap_obs.mean(),h.mae.mean(),h.truth.abs().mean(),h.hit.mean(),d.hit.sum(),spearmanr(h.truth,h.estimate).statistic if key[1]!='flat' else np.nan,v.reversed.sum(),v[v.reversed].both.sum(),v[~v.reversed].predicted.mean()])
 o=pd.DataFrame(results,columns='pool model fd forests panels rank gap_mae gap_pred gap_obs fd_mae zero_mae hit count rho reversals correct false_flip'.split())
 o.to_csv('summary.csv',index=False)
 print(o[(o.pool.isin(['known','sdm','regional']))&(~o.model.isin(['flat','spacing']))].round(3).to_string(index=False))

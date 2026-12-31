from analyze import *
out=[]
def fit(v,q,name,source='reg15',weight='pair',perm=1999):
 q=q.dropna(subset=[source]);v=v[v.forestA.isin(q.index)&v.forestB.isin(q.index)].copy()
 q=q.loc[sorted(set(v.forestA)|set(v.forestB))]
 if len(v)<5:return
 ids=v.pair if weight=='pair' else (v.forestA+'|'+v.forestB if weight=='forestpair' else v.lower)
 w=1/ids.map(ids.value_counts()).values;w/=w.sum()
 A=q.index.get_indexer(v.forestA);B=q.index.get_indexer(v.forestB)
 x=q[['op',source]].values;z=(x-x.mean(0))/x.std(0)
 y=v[['lower_up','upper_down','compression']].values*np.sign(v.opB-v.opA).values[:,None]
 y=np.c_[y,y[:,0]-y[:,1]]
 rng=np.random.default_rng(714)
 idx=rng.permuted(np.tile(np.arange(len(q)),(perm,1)),axis=1)
 def score(Z):
  X=Z[:,B]-Z[:,A]
  Xt=X.transpose(0,2,1)*w
  inv=np.linalg.pinv(Xt@X)
  beta=inv@Xt@y
  cost=((X@beta-y)**2*w[None,:,None]).sum(1)
  return 1-cost/(w@y**2),beta
 r2,beta=score(z[None])
 sims=np.concatenate([score(z[j])[0] for j in np.array_split(idx,30)])
 pp=(1+(sims>=r2-1e-10).sum(0))/(1+perm)
 for j,metric in enumerate(['lower_up','upper_down','compression','asymmetry']):
  out.append([name,source,weight,len(q),len(v),v.pair.nunique(),metric,beta[0,0,j],beta[0,1,j],r2[0,j],pp[j],w@v[metric].values if j<3 else np.nan])
obs=p.set_index(['forest','bat']).n
for t in 'AB':
 for role in ['lower','upper']:h[role+'n'+t]=obs.reindex(pd.MultiIndex.from_arrays([h['forest'+t],h[role]])).values
for src in ['reg15','reg5','count']:
 for nm in ['pair','forestpair','lower']:fit(h,f,'main',src,nm)
 fit(h,f.drop(index='Paracou'),'no_Paracou',src)
 fit(h[h[['lowernA','lowernB','uppernA','uppernB']].min(axis=1)>=10],f,'n10',src)
 fit(h,f.dropna(subset=['reg5','reg15']),'common',src)
 fit(h[h['rank']!=0],f,'third_forest',src)
pd.DataFrame(out,columns='label source weight forests comparisons pairs response beta_op beta_food r2 p_joint mean'.split()).to_csv('joint.csv',index=False)
# Local diet changes, deduplicate same bat and forest pair across partners.
m=local.query('grade=="same_survey"').dropna(subset=['genus_stature']).drop_duplicates(['forest','bat_key','food_key'])
m=m.groupby(['forest','bat_key']).genus_stature.mean().reset_index().rename(columns={'bat_key':'bat'})
u=p.merge(m,on=['forest','bat'])
u=u.merge(u,on='bat',suffixes=('A','B')).query('forestA<forestB').copy()
u['change_stature']=u.genus_statureB-u.genus_statureA;u['change_upper']=u.upper_shareB-u.upper_shareA
u.to_csv('local.csv',index=False)
print(u[['bat','forestA','forestB','change_stature','change_upper']].round(3).to_string(index=False))

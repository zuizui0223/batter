from report import *
assert len(df)==2560 and df.ok.all()
print('nested failures')
a=df.pivot(index=keys+['tree'],columns='model',values='dev')
for k in mods:
 for l in mods:
  if set(mods[k])<set(mods[l]) and (a[k]-a[l]).min()<-.001:print(k,l,(a[k]-a[l]).min(),(a[k]<a[l]-.001).sum())
d=pd.read_csv('distinguish.csv')
assert len(d)==360
z=df.query("model=='shared'").copy()
z['rho']=np.tanh(z.z)
z['r_tip']=z.rho/np.cosh((z.la-z.lb)/2)
u=z.groupby(keys)[['rho','r_tip']].median().reset_index()
q=d.groupby(['tag','trait','niche','tree'])[['correct','decisive']].mean().groupby(level=[0,1,2]).median().reset_index()
v=s.merge(u).merge(q,how='left')
v.loc[(v.adj!='full')|(v.eta>0),['correct','decisive']]=np.nan
v.to_csv('evidence.csv',index=False)
print(v[['tag','adj','eta','trait','niche','shared_gain','adv_N','r_tip','correct','decisive','shared_wins','both_wins','both_S_wins']].round(2).to_string(index=False))

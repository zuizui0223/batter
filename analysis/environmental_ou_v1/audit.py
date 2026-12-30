from model import *
def read(k):return pd.read_csv(k+'.csv',keep_default_na=False,na_values=[''])
def subset(f,tag):return f[(f.panel==tag)&(f.scenario=='BM')&(f.model=='OU')]
a=pd.concat([read('main'),read('extra')])
rows=[]
for file in ['instant','integrated','histories']:
 r=read(file)
 if file!='integrated':r=r[r.model=='OU']
 else:r['scenario']='integrated'
 for (tag,sc,target),q in r.groupby(['panel','scenario','trait']):
  v=q.pivot(index='tree',columns='env',values='aicc')
  u=subset(a,tag);u=u[u.trait==target].pivot(index='tree',columns='env',values='aicc')
  if file!='integrated':assert np.allclose(v['null'],u['null'],atol=1e-4)
  for env in v:
   if env=='null':continue
   g=u['null']-v[env];ad=v[env]-u[env]
   w=dict(test=file,panel=tag,envhistory=sc,trait=target,env=env,gain=g.median(),gain2=(g>2).sum(),primary_adv=ad.median(),primary_wins2=(ad>2).sum())
   if 'climate' in v:w.update(clim_adv=(v.vegetation-v.climate).median(),clim_wins=sum(v.vegetation>v.climate))
   rows.append(w)
out=pd.DataFrame(rows)
out.to_csv('audit.csv',index=False)
print(out[(out.panel=='sound')|(out.panel=='fruit')|(out.panel=='capture')].round(2).to_string(index=False))

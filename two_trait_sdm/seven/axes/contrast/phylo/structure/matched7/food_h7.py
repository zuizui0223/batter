"""Matched resource and assemblage extensions to the seven-layer holdouts."""
from h7 import *
from types import FunctionType
genera='Ficus Cecropia Piper Solanum Vismia'.split()
gb=pd.read_csv('food_gbif.csv')
diet=pd.read_csv('food_weights.csv').set_index('key')[genera]
assert np.allclose(diet.sum(1),1)
wing=pd.read_csv('food_digits.csv').set_index('key').D
keys=data.drop_duplicates('key').set_index('key').digit
inventory=pd.read_csv('food_inventory.csv').rename(columns={'forest':'f'}).assign(H=1.)
def context():
 rows=[]
 for f in forests:
  p=profiles.set_index('f').loc[f,layers].values.astype(float)
  h=H[H.f==f]
  sites={'H':h,'known':inventory[inventory.f==f],'common':h[h.key.isin(H.groupby('key').size().loc[lambda x:x==8].index)]}
  sites['third']=sites['known'][~sites['known'].key.isin(['artibeus_lituratus','carollia_perspicillata','sturnira_lilium'])]
  for k,x in keys.items():
   row=dict(f=f,key=k)
   for src,u in sites.items():
    v=u[(u.key!=k)&u.key.isin(wing.index)]
    diff=x-v.key.map(wing).values
    row[src+'_n']=len(v)
    row[src]=np.average(diff*np.exp(-.5*(diff/.1)**2),weights=v.H) if len(v)>0 else np.nan
    if src=='third':row[src]=np.sum(diff*np.exp(-.5*(diff/.1)**2))/10
   for km in [5,10,25]:
    q=gb[(gb.f==f)&(gb.halfwidth_km==km)].iloc[0]
    count=q[genera].values.astype(float)
    if count.sum()<10 or min(count[:2].sum(),count[2:].sum())==0 or k not in diet.index:continue
    for cut in ([2,3] if km==10 else [2]):
     for name,abund in [('local',np.log1p(count)),('flat',np.ones(5))]:
      use=diet.loc[k].values*abund
      mass=p*np.where(np.arange(7)<cut,use[2:].sum(),use[:2].sum())
      if mass.sum()>0:row[name+str(km)+'_'+str(cut)]=mass@Z/mass.sum()
   rows.append(row)
 return pd.DataFrame(rows)
ctx=context()
def features(a,b,model):
 base,food,comm=model
 X,B=inputs(a,b,base)
 v=pd.concat([a,b],ignore_index=True)
 for name in [food,comm]:
  if not name:continue
  # Center separately for each species using training landscapes only.
  h=ctx[ctx.f.isin(a.f.unique())]
  mu=h.groupby('key')[name].mean()
  col=ctx[name]-ctx.key.map(mu)
  sd=col[ctx.f.isin(a.f.unique())].std()
  z=pd.Series(col.values,index=pd.MultiIndex.from_frame(ctx[['f','key']])).reindex(pd.MultiIndex.from_frame(v[['f','key']])).values
  z=np.nan_to_num(z/max(sd,1e-8),nan=0).clip(-2.5,2.5)
  X=np.column_stack([X,z])
 return X,B
# Reuse the original fitter unchanged, replacing only its design function.
fit_local=FunctionType(train.__code__,dict(train.__globals__,inputs=features))
configs_food=[('simple','local10_2',''),('simple','','H'),('simple','local10_2','H'),('simple','local5_2','H'),('simple','local25_2','H'),('simple','local10_2','known'),('simple','local10_2','common'),('simple','flat10_2','H'),('simple','local10_3','H'),('full','local10_2','H'),('simple','','known'),('simple','local25_2','known'),('simple','local10_2','third'),('simple','','third'),('simple','flat10_2','known'),('simple','local5_2','known'),('simple','local25_2','')]
def task_local(arg):
 i,k=arg;fold=folds[k];mask=data.f.isin(fold)
 a=data[~mask].copy();b=data[mask].copy()
 p,Q,sim,info=fit_local(a,b,configs_food[i],.02,'split10',1200,20261224+k)
 return p,Q
if __name__=='__main__':
 ctx.to_csv('food_context.csv',index=False)
 print(ctx.groupby('f')[['local10_2','H','known']].count(),flush=True)
 with Pool(5) as pool:
  for i,model in enumerate(configs_food):
   if i<int(os.environ.get('START_FOOD',0)):continue
   results=pool.map(task_local,[(i,k) for k in range(len(folds))])
   np.savez_compressed('local_'+str(i)+'.npz',**{str(k)+n:x for k,row in enumerate(results) for n,x in zip(['p','Q'],row)})
   print(i,model,flush=True)

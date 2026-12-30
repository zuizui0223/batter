import pandas as pd,numpy as np,os
def summary(df):
 keys=['panel','scenario','trait','tree']
 res=[]
 for (tag,sc,trait),z in df.groupby(keys[:3],sort=False):
  m=z.pivot(index='tree',columns=['model','env'],values='aicc')
  for label in z.env.unique():
   if label=='null':continue
   x=z[(z.model=='OU')&(z.env==label)].set_index('tree')
   base=m['OU','null'];y=m['OU',label];adv=m.loc[:,[('BM',label),('IID',label)]].min(axis=1)-y
   gap=base-y
   h=x.half
   rec=dict(panel=tag,scenario=sc,trait=trait,n=int(z.n.iloc[0]),env=label,gain=gap.median(),min_gain=gap.min(),max_gain=gap.max(),gain_gt2=(gap>2).sum(),vs_static=adv.median(),beats_static=(adv>2).sum(),half=h.median(),noise=x.noise.median(),pure_gain=(m['OU_only','null']-m['OU_only',label]).median())
   if 'climate' in z.env.values:rec['clim_adv']=(m['OU','vegetation']-m['OU','climate']).median();rec['clim_wins']=(m['OU','vegetation']>m['OU','climate']).sum()
   for a in ['capture','food_height','acoustic','rain','cold_winter','season','trees','height','lai']:
    if a in x and x[a].notna().all():rec['b_'+a]=x[a].median()
   res.append(rec)
 return pd.DataFrame(res)
if __name__=='__main__':
 a=summary(pd.concat([pd.read_csv(k+'.csv',keep_default_na=False,na_values=['']) for k in ['main','extra'] if os.path.exists(k+'.csv')]))
 a.to_csv('summary.csv',index=False);print(a.iloc[:,:15].round(2).to_string(index=False))

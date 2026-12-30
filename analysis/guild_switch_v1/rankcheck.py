from data import *
res=[]
for panel,x in [('complete',s),('all',u[~u.rank_only & (u.g!='o')]),('strict',s[(s.g=='F')|(s.diet_invertebrate_pct>=90)]),('all90',u[~u.rank_only & (u.g!='o')&((u.g=='F')|(u.diet_invertebrate_pct>=90))]),('n10',s[s.n>=10])]:
 for site,j in x.groupby('site'):
  w=j.groupby('g').upper_share.agg(['mean','size'])
  for gs in ['FAG','FA','AG','FG']:
   if not set(gs)<=set(w.index) or min(w.loc[list(gs),'size'])<2:continue
   v=w['mean'].to_dict()
   order=''.join(sorted(gs,key=lambda a:-v[a]))
   res.append([panel,site,gs,order,*[v.get(k) for k in 'FAG']])
r=pd.DataFrame(res,columns='panel site groups order F A G'.split());r.to_csv('orders.csv',index=False)
print(r.groupby(['panel','groups','order']).size())
print(r[(r.panel=='all')&(r.groups=='FAG')])
i=pd.read_csv('interactions.csv')
assert i.query('panel=="paired" and groups=="FAG"').records.item()==69
assert np.isclose(i.query('panel=="paired" and groups=="FA"').p.item(),.751735795)
assert (r.query('panel=="complete" and groups=="FAG"').order=='AFG').sum()==4

from evaluate import *
rows=[]
for f,g in combinations(F.index,2):
 for m in ['capture','acoustic']:
  if (f,m) not in groups or (g,m) not in groups:continue
  a,b=[groups[x,m].set_index('bat').upper_share for x in [f,g]]
  s=a.index.intersection(b.index)
  if len(s)<3:continue
  pr=fit([f,g])
  for k,tag in enumerate(['sensory','motor']):
   def Q(z):return fd(idx(z.index),z.values,np.ones(len(z)))[k]
   x,y=Q(a),Q(b);u,v=Q(a.loc[s]),Q(b.loc[s])
   l,h=[fd(idx(s),pr(j,m,idx(s),np.ones(len(s)))['integrated'],np.ones(len(s)))[k] for j in [f,g]]
   rows.append([f,g,m,tag,len(s),x,y,u,v,l,h,x*y<0,u*v<0,u*l>0 and v*h>0,np.abs(u-v),np.abs(l-h)])
d=pd.DataFrame(rows,columns='f g method fd n full1 full2 common1 common2 pred1 pred2 original reversal correct observed_change predicted_change'.split())
d.to_csv('common.csv',index=False)
for n in [3,5]:
 for tag,h in d[d.n>=n].groupby('fd'):
  print(n,tag,len(h),h.original.sum(),(h.original & h.reversal).sum(),h.reversal.sum(),(h.reversal & h.correct).sum(),h.observed_change.mean(),h.predicted_change.mean())

from traits import *
from scipy.stats import t
env=['rh99_5km','pgap_5km','middle_5km','resource15']
E=pd.read_csv('../inputs/environment.csv').groupby('cluster')[env].first()
rows=[]
for m,h in raw.groupby('method'):
 H=h.groupby(['cluster','forest']).apply(lambda x:x.set_index('bat').upper_share.to_dict(),include_groups=False).to_dict()
 for a,c in combinations(sorted(h.bat.unique()),2):
  i,j=ids.get_indexer([a,c])
  if not np.isfinite(diet[i,j]):continue
  pool=lambda x:set(k[0] for k,v in H.items() if x in v)
  l,r=pool(a),pool(c)
  if len(l&r)<2 or not l-r or not r-l:continue
  for (f,s),v in H.items():
   if not {a,c}<=v.keys():continue
   for x,y,side in [(a,c,1),(c,a,-1)]:
    for (u,q),w in H.items():
     if u in pool(y) or x not in w:continue
     anchors=sorted(v.keys()&w.keys()-{x,y})
     if len(anchors)<2:continue
     shift=np.mean([v[k]-w[k] for k in anchors])
     row=dict(method=m,a=a,b=c,pair=m+'|'+a+'|'+c,f=f,u=u,side=side,n=len(anchors),raw=side*(v[x]-w[x]),delta=side*(v[x]-w[x]-shift),co=side*(v[x]-v[y]),wing=z.ratio.iloc[i]-z.ratio.iloc[j],low=z.lower_call.iloc[i]-z.lower_call.iloc[j],long=z.long_call.iloc[i]-z.long_call.iloc[j],size=mass[i,j],kin=K[i,j],food=diet[i,j],same=g[i]==g[j],fruit=g[i]==g[j]=='fruit',sim=diet[i,j]*np.exp(-.5*(wing[i,j]**2+sound[i,j]**2)),genus=a.split('_')[0]==c.split('_')[0])
     for k in env:row[k]=side*(E[k].get(f,np.nan)-E[k].get(u,np.nan))
     rows.append(row)
D=pd.DataFrame(rows)
D.to_csv('matches.csv.gz',index=False)

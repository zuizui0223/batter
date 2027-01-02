from cohort import *
R=[]
for name,n,h in [('base',0,D[D.same]),('fine',0,D[D.same&D.pair.isin(P.dropna(subset=['fine']).index)]),('structure',3,D[D.same]),('env',4,D[D.same]),('config',6,D[D.same]),('fruit',4,D[D.fruit])]:
 h=h.dropna(subset=E[:n])
 v=collapse(h,n);h=h[h.pair.isin(v.index)]
 def stat(u):
  x=u[['sound','fine' if name=='fine' else 'food','dwing','size','mass','kin','capture']+E[:n]].astype(float)
  x=(x-x.groupby(u.guild).transform('mean')).values
  return np.linalg.lstsq(x,u[Y].values,rcond=None)[0][0]*.2
 f=set(h.f)|set(h.u);j=np.array([stat(collapse(h[(h.f!=i)&(h.u!=i)],n)) for i in f])
 m=stat(v);ci=j.std(0)*np.sqrt(len(f)-1)*t.ppf(.975,len(f)-1)
 for i,y in enumerate(Y):R.append([name,len(v),y,m[i],m[i]-ci[i],m[i]+ci[i]])
o=pd.DataFrame(R,columns='model pairs y beta lo hi'.split())
o.to_csv('sound.csv',index=False);print(o.query("y=='aligned'").round(3))

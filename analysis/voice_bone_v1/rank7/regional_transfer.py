from regions import *
L=pd.read_csv(folder.parent/'links.csv' if folder!=Path('.') else 'links.csv').query("group=='bone'").copy()
E=env.loc[env.index.isin(set(L.f1)|set(L.f2))].copy()
assert len(E)==15
L=L[L.f1.isin(E.index)&L.f2.isin(E.index)].copy()
L['y']=100*(abs(L.dif2)-abs(L.dif1))
L['held']=L.f1+'|'+L.f2;L['p1']=L.f1;L['p2']=L.f2
L['sa']=L.s1
def predict(z,pool,r,features):
 tr=z[z.region!=r];te=z[z.region==r]
 assert not (set(tr.f1)|set(tr.f2))&(set(te.f1)|set(te.f2))
 ev=E[['temperature','tree','lat','lon']].copy()
 t=ev.loc[pool!=r]
 ev=(ev-t.mean())/t.std()
 ev['product']=ev.tree*ev.temperature
 def x(v):return ev.loc[v.f2,features].values-ev.loc[v.f1,features].values
 X=x(tr);w=weight(tr);cross=X.T@(w[:,None]*X)
 beta=np.linalg.solve(cross+np.diag(np.diag(cross)*.10),X.T@(w*tr.y.values))
 return x(te)@beta
def partial(z):
 w=weight(z)
 X=E.loc[z.f2,['temperature','tree']].values-E.loc[z.f1,['temperature','tree']].values
 X[:,1]/=10
 return np.linalg.lstsq(X*np.sqrt(w[:,None]),z.y.values*np.sqrt(w),rcond=None)[0]
rows=[];co=[]
for scheme in ['main','west60','broad','longitude']:
 reg=blocks(E,scheme)
 a=L[L.f1.map(reg)==L.f2.map(reg)].copy();a['region']=a.f1.map(reg)
 s=a[a.order==1]
 for scope,z in [('stable',s),('all',a),('min3',s[s.groupby('held').s1.transform('size')>=3]),('other',s[(s.s1!='artibeus_lituratus')|(s.s2!='carollia_perspicillata')])]:
  if scope=='stable':
   for f in E.index:
    h=z[(z.f1!=f)&(z.f2!=f)]
    co.append([scheme,'omit_'+f,*partial(h)])
  co.append([scheme,scope,*partial(z)])
  for model,cols in [('temperature',['temperature']),('tree',['tree']),('both',['temperature','tree']),('interaction',['temperature','tree','product']),('geo',['lat','lon'])]:
   for key in sorted(z.region.unique()):
    t=z[z.region==key];w=weight(t);e=predict(z,reg,key,cols)
    rows.append([scheme,scope,model,key,t.held.nunique(),len(t),w@np.where(abs(e*t.y)<1e-9,.5,e*t.y>0),w@abs(t.y),w@abs(t.y-e),w@(abs(t.y)-abs(t.y-e))])
o=pd.DataFrame(rows,columns='scheme scope model region edges rows direction fixed mae gain'.split())
o.to_csv('regional_transfer.csv',index=False)
pd.DataFrame(co,columns='scheme sample temperature tree10'.split()).to_csv('regional_slopes.csv',index=False)
print(o.query("scheme=='main' and scope=='stable'").round(3).to_string(index=False))
print(o.query("scope=='stable'").groupby(['scheme','model'])[['direction','gain']].mean().round(3))


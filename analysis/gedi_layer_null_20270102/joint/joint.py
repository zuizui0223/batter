from cohort import *
R=[];B=[];L=[]
def test(name,h,n=0,score='joint',raw=False):
 h=h.dropna(subset=E[:n])
 v=collapse(h,n,raw).dropna(subset=[score]);h=h[h.pair.isin(v.index)]
 fs=sorted(set(h.f)|set(h.u));sp=sorted(set(v.a)|set(v.b))
 sd=v[score].std()
 def calc(u):
  cols=[score,'dwing','size','mass','kin','capture']+E[:n]
  x=u[cols].astype(float)
  x=x-x.groupby(u.guild).transform('mean')
  y=u[Y].values
  def slope(x):
   a=x[:,0]-x[:,1:]@np.linalg.lstsq(x[:,1:],x[:,0],rcond=1e-9)[0]
   return a@y/(a@a)*sd if a@a>1e-10 else np.full(4,np.nan)
  out=[slope(x.values)]
  if score=='joint':
   m=u[['food','sound']]
   out.append(slope(np.c_[x,m-m.groupby(u.guild).transform('mean')]))
  return np.array(out)
 def desc(u):
  b=group(u);hi=u[b=='high'];lo=u[b=='low']
  return np.array([hi[Y].mean(),lo[Y].mean(),hi[Y].mean()-lo[Y].mean()])
 a=calc(v);l=desc(v);F=[];G=[]
 for f in fs:
  u=collapse(h[(h.f!=f)&(h.u!=f)],n,raw)
  F.append(calc(u));G.append(desc(u))
 J=np.array([calc(v[(v.a!=i)&(v.b!=i)]) for i in sp])
 def ci(x):return np.std(x,axis=0)*np.sqrt(len(fs)-1)*t.ppf(.975,len(fs)-1)
 for i,lab in enumerate(['index','interaction'][:len(a)]):
  for j,y in enumerate(Y):
   coef=a[i,j];half=ci(F)[i,j]
   R.append([name,lab,y,len(fs),len(sp),len(v),sd,coef,coef-half,coef+half,np.min(F,axis=0)[i,j],np.max(F,axis=0)[i,j],J[:,i,j].min(),J[:,i,j].max()])
   L.extend([[name,lab,y,k,w[i,j]] for k,w in zip(fs,F)])
 if name in ['same','fruit','environment','gedi','raw']:
  for i,lab in enumerate(['high','low','high-low']):
   for j,y in enumerate(Y):
    a1=l[i,j];m1=ci(G)[i,j]
    B.append([name,lab,y,a1,a1-m1,a1+m1])
S=D[D.same]
test('same',S)
test('all',D)
test('fruit',D[D.fruit])
test('capture',S[S.method=='capture'])
test('anchors4',S[S.n>=4])
test('raw',S,raw=True)
test('fine',S,score='finejoint')
test('minimum',S,score='minimum')
test('gedi',S,3)
test('environment',S,4)
test('fruit_environment',D[D.fruit],4)
test('configuration',S,6)
test('matched',S.dropna(subset=E[:4]))
o=pd.DataFrame(R,columns='sample term response groups species pairs sd beta lo hi fmin fmax smin smax'.split())
o.to_csv('effects.csv',index=False)
pd.DataFrame(L,columns=['sample','term','y','forest','beta']).to_csv('leaveout.csv',index=False)
pd.DataFrame(B,columns='sample band y beta lo hi'.split()).to_csv('bands_ci.csv',index=False)
d=pd.DataFrame([describe(v) for _,v in v0[v0.same].groupby('band',observed=True)],columns='n food sound rank0 rank1 change gap0 gap1 gap sitegap weighted0 weighted1 gained lost'.split(),index=['low','mid','high'])
d.to_csv('bands.csv')
print(cut,d.round(3).to_string())
print(o.query("term=='index' and response in ['rank','gap'] or sample=='same'").round(3).to_string(index=False))

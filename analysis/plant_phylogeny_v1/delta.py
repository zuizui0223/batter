from analysis import *
a=pd.read_csv('comparisons.csv.gz')
ix=pd.Index(trees['keys']).get_indexer(z.index)
T=trees['C'][:,0,0,None,None]-trees['C'][:,ix][:,:,ix]
dist=np.median(T,axis=0)
rng=np.random.default_rng(234)
B=4999;finger=z.finger.values;mass=z.mass.values
family=draws(z.family.values,B,rng);genus=draws(z.index.str.split('_').str[0].values,B,rng)
out=[]
diff={}
for (sample,cut),s in a.groupby(['sample','cut']):
 if cut==60:continue
 if cut:s=s[s.strict]
 for label in ['all','old','recent']:
  t=dist[s.i,s.j];b=s if label=='all' else s[t>=10] if label=='old' else s[t<10]
  i=b.i.values;j=b.j.values
  if len(i)<8:continue
  assert (z.index[i]==b.bat1).all()
  U=(1/b.groupby('unit').unit.transform('size').to_numpy())**.5
  for test in ['centroid','signed','relatedness']:
   if test=='relatedness' and cut:continue
   A=np.c_[np.ones(len(i)),abs(mass[i]-mass[j]),np.log1p(dist[i,j])]
   if test=='centroid':A=np.c_[A,b.age];y=abs(b.dh.values)
   elif test=='signed':A=(mass[i]-mass[j])[:,None];y=b.dh.values
   else:y=b.age.values
   Q=np.linalg.qr(A*U[:,None])[0];y=y*U;y-=Q@(Q.T@y)
   # express statistic via a species-level matrix for signed tests
   def sim(X):
    vals=[]
    for D in np.array_split(X,max(1,len(X)//500)):
     x=D[:,i]-D[:,j]
     if test!='signed':x=abs(x)
     x=x.T*U[:,None];x-=Q@(Q.T@x)
     vals.extend((y@x)/(np.linalg.norm(y)*np.linalg.norm(x,axis=0)))
    return np.array(vals)
   r=sim(finger[None,:])[0]
   perms=np.array([sim(finger[o]) for o in (family,genus)])
   ps=(1+(abs(perms)>=abs(r)-1e-12).sum(axis=1))/(B+1)
   if label=="old":diff[sample,cut,test]=(r,perms)
   if label=="recent":
    s0,p0=diff[sample,cut,test];print(sample,cut,test,round(s0-r,3),(1+(abs(p0-perms)>=abs(s0-r)-1e-12).sum(axis=1))/(B+1))
   out.append([sample,cut,label,test,len(i),len(set(i)|set(j)),b.unit.nunique(),len(set(zip(i,j))),r,*ps])
r=pd.DataFrame(out,columns='sample cut age test rows bats units pairs r p_family p_genus'.split())

from evaluate import *
def flex(omit):
 tr=pd.concat([d for (f,m),d in groups.items() if f not in omit])
 ff=F.drop(index=list(omit));env=(F-ff.mean())/ff.std()
 ref=T.loc[tr.bat.unique()];z=((T-ref.mean())/ref.std()).values
 def x(f,m,i):
  w=z[i];g=pd.get_dummies(t.guild,dtype=float).values[i]
  A,J,R=env.loc[f];p=t.fruit.values[i]
  return np.c_[w[:,:5],g,np.repeat(m=='capture',len(i)),np.eye(len(t))[i],np.tile([A,J,R],(len(i),1)),w[:,[0,2,4]]*A,w[:,[0,2,4]]*J,p*R,p*w[:,4]*J]
 X=[];Y=[];W=[]
 for (f,m),h in tr.groupby(['cluster','method']):
  X.extend(x(f,m,idx(h.bat)));Y.extend(logit(.025+.95*h.upper_share));W.extend([1/len(h)]*len(h))
 a=np.array(X);w=np.array(W);w/=w.sum();y=np.array(Y);mu=w@a
 b=np.linalg.solve((a-mu).T@(w[:,None]*(a-mu))+.15*np.eye(a.shape[1]),(a-mu).T@(w*y))
 return lambda f,m,i:expit(w@y+(x(f,m,i)-mu)@b)
d=pd.read_csv('common.csv')
a=[]
for (f,g),v in d.groupby(['f','g']):
 pr=flex([f,g])
 for row in v.itertuples():
  m=row.method;s=idx(groups[f,m].bat[groups[f,m].bat.isin(groups[g,m].bat)])
  j=['sensory','motor'].index(row.fd)
  l,h=[fd(s,pr(k,m,s),np.ones(len(s)))[j] for k in [f,g]]
  a.append([f,g,m,row.fd,row.n,row.reversal,l,h,l*row.common1>0 and h*row.common2>0,abs(l-h),abs((l-h)-(row.common1-row.common2)),row.observed_change])
o=pd.DataFrame(a,columns='f g method fd n reversal pred1 pred2 correct magnitude error baseline'.split());o.to_csv('flexible_common.csv',index=False)
for k,h in o[o.n>=5].groupby('fd'):print(k,len(h),h.reversal.sum(),h[h.reversal].correct.sum(),h[['magnitude','error','baseline']].mean())
res=[]
for f in F.index:
 pr=flex([f])
 for (z,m),h in groups.items():
  if z!=f:continue
  i=idx(h.bat);w=np.ones(len(i));y=h.upper_share.values
  for pol,(j,H) in dict(known=(i,w),**pools(f,m,[f])).items():
   for k,(real,pred) in enumerate(zip(fd(i,y,w),fd(j,pr(f,m,j),H))):
    res.append([f,m,pol,['sensory','motor'][k],real,pred,real*pred>0,abs(real-pred)])
o=pd.DataFrame(res,columns='f m pool fd obs pred hit mae'.split());o.to_csv('flexible.csv',index=False)
print(o.groupby(['pool','fd','f']).mae.mean().groupby(level=[0,1]).mean())

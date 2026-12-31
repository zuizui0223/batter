from split import *
out=[]
def fit(v,label,ref='stable',perm=0,omit='',tree=-1,phy=.5):
 v=v.reset_index(drop=True);h=data(v)
 if ref=='stable':h=h[h.stable].copy();one=(h.gapA<0).values
 else:h=h[h['rank']!=0].copy();one=(h['rank']<0).values
 if h.pair.nunique()<8:return
 low,negup=ends(h,ref);y=np.r_[low,-negup]
 lo=np.where(one,h.bat1,h.bat2);hi=np.where(one,h.bat2,h.bat1)
 ids=np.r_[lo,hi];U=traits(v.loc[v.bat.isin(ids)])
 cols=['combo','short','ratio','mass']
 if label=='bones':
  U['bone_combo']=U.short*U.alloc;cols+=['bone_combo','alloc']
 if label=='frequency':cols+=['voice_low']
 S=U.loc[ids,cols].values;role=np.repeat([-.5,.5],len(h))
 # slopes for each role with survey method and guild adjustments
 G=pd.get_dummies(h.guild+'|'+h.method,dtype=float).values
 M=np.c_[S,np.tile(G,(2,1))];D=np.c_[M,M*role[:,None]]
 f,ix=permutations(v,perm)
 diff=(f.op.values[ix[:,f.index.get_indexer(h.forestB)]]-f.op.values[ix[:,f.index.get_indexer(h.forestA)]])/f.op.std(ddof=0)
 w=np.tile(weights(h)*h.pair.nunique(),2)
 # Weighted normal equations and species-level random slopes through Woodbury
 key=pd.Index(np.unique(ids));k=keys.get_indexer(key)
 K=(1-phy)*np.eye(len(k))+phy*(C.mean(0) if tree<0 else C[tree])[np.ix_(k,k)]
 Z=np.eye(len(k))[key.get_indexer(ids)]
 Q=np.linalg.inv(K)
 m=M.shape[1]
 W=np.zeros((4*len(cols),2*m))
 for j in range(len(cols)):
  W[4*j,j]=W[4*j+1,j]=1;W[4*j,m+j]=-.5;W[4*j+1,m+j]=.5;W[4*j+2,m+j]=-1;W[4*j+3,j]=2
 def solve(x):
  z=w*x*x;r=w*x*y
  cross=D.T@(z[:,None]*Z)
  A=cross@np.linalg.inv(Q+np.diag(Z.T@z))
  gram=D.T@(z[:,None]*D)-A@cross.T
  inv=np.linalg.pinv(gram,rcond=1e-10)
  b=W@inv@(D.T@r-A@(Z.T@r))
  b[np.max(abs(W@inv@gram-W),axis=1)>1e-5]=np.nan
  return b
 b=solve(np.tile(diff[0],2));pp=np.full(len(b),np.nan)
 if perm:
  sim=np.array([solve(np.tile(x,2)) for x in diff[1:]])
  pp=(1+np.sum(abs(sim)>=abs(b)-1e-10,axis=0))/(1+np.isfinite(sim).sum(0))
 for i,term in enumerate(cols):
  for j,role in enumerate(['lower','upper','lower_minus_upper','lower_plus_upper']):
   out.append([label,ref,omit,tree,term,role,len(set(h.forestA)|set(h.forestB)),len(key),h.pair.nunique(),len(h),b[4*i+j],pp[4*i+j]])
def save():
 pd.DataFrame(out,columns='case rank_source omit tree term role forests species pairs comparisons beta shuffle'.split()).to_csv('roles.csv',index=False)
if __name__=='__main__':
 v=panel()
 for ref in ['stable','external']:
  fit(v,'main',ref,1999);save()
  for i in v.forest.unique():fit(panel(omit=i),'drop',ref,omit=i)
  for i in range(20):fit(v,'tree',ref,tree=i)
  for l in ['bones','frequency','nonEU','fruit','insects']:fit(panel(mode=l),l,ref,499)
  fit(panel(cut=10),'n10',ref,499);fit(panel('ten'),'ten',ref,499);fit(panel('overlap'),'overlap',ref,499);save()

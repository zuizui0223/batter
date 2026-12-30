from run import *
from scipy.linalg import cholesky
from scipy.stats import false_discovery_control
df=pd.read_csv('main.csv').query("model=='S'")
rng=np.random.default_rng(1301);B=999;rows=[]
for (tag,j),g in df.groupby(['tag','tree']):
 L,z,Z=inputs(tag,j);n=len(z)
 os.chdir('../environmental_ou_v1');A=m.data(tag)[4];os.chdir(os.path.dirname(os.path.abspath(__file__)))
 T=np.r_[np.zeros(n),L[:,2]];v=T*0;D=np.vstack([np.eye(n),np.zeros((n-1,n))]);P=[]
 for i,(l,r,h,_) in enumerate(L,n):
  l,r=int(l),int(r);a=h-T[l]+v[l];b=h-T[r]+v[r]
  v[i]=a*b/(a+b);D[i]=(b*D[l]+a*D[r])/(a+b);P.append((D[l]-D[r])/np.sqrt(a+b))
 P=np.array(P);R=P-(P@A)@A.T
 old=L[:,2]>=10;H=squareform(cophenet(L))
 def delta(x,y):
  def r(i):
   a=x[i];b=y[i];return (a*b).sum(0)/np.sqrt((a*a).sum(0)*(b*b).sum(0))
  return r(old)-r(~old)
 for u in g.itertuples():
  obs=delta(P@Z[u.trait],P@Z[u.niche])
  a,b=np.log(2)/u.half_t,np.log(2)/u.half_n
  cross=2*np.sqrt(a*b)*u.rho/(a+b)*np.exp(-(a+b)*H)
  K=np.block([[np.exp(-2*a*H),cross],[cross,np.exp(-2*b*H)]])
  X,Y=np.split(cholesky(K,lower=True)@rng.normal(size=(2*n,B)),2)
  d=delta(R@X,R@Y)
  p=min(1,2*(1+min((d>=obs).sum(),(d<=obs).sum()))/(B+1))
  rows.append([tag,j,u.trait,u.niche,obs,*np.quantile(d,[.025,.5,.975]),p])
f=pd.DataFrame(rows,columns='tag tree trait niche delta lo center hi p'.split())
f['q']=f.groupby('tree').p.transform(lambda a:false_discovery_control(a.values))
f.to_csv('null.csv',index=False)
print(f.groupby(['tag','trait','niche']).agg(d=('delta','median'),p=('p','median'),q=('q','median'),wins=('q',lambda q:(q<.05).sum())))

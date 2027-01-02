import numpy as np,pandas as pd
from scipy.special import softmax,ndtr,stdtr
from scipy.optimize import brentq
from pathlib import Path
import sys
grid=int(sys.argv[1]) if len(sys.argv)>1 else 501
out=[]
def report(tag,n,terms,lp,mu,sd,axis,df=None,transform=lambda v:v):
 w=softmax(lp)
 assert np.all(axis==0) or w[-1]<1e-4
 for j,name in enumerate(terms):
  a,b=mu[:,j],sd[:,j]
  def cdf(v):
   z=(v-a)/b
   return w@(ndtr(z) if df is None else stdtr(df,z))
  q=[transform(brentq(lambda v:cdf(v)-p,(a-12*b).min(),(a+12*b).max())) for p in [.025,.5,.975]]
  out.append([tag,n,name,*q,1-cdf(0),axis@w])
def normal(tag,y,X,V,B,prior,tau,n,trans=lambda v:v):
 # y~N(X beta,V+tau^2 B); integrate beta then tau
 scale=np.asarray(prior)**2
 x=X.to_numpy();a=scale[:,None]*x.T
 r=(np.arange(grid)+.5)*6*tau/grid
 M=V+x@a+r[:,None,None]**2*B
 inv=np.linalg.inv(M);K=a@inv
 mu=K@y;sd=np.sqrt(scale-(K*a).sum(-1))
 lp=-.5*(np.linalg.slogdet(M)[1]+(inv@y)@y+(r/tau)**2)
 report(tag,n,X.columns,lp,mu,sd,r,transform=trans)
e=pd.read_csv('effects.csv')
for trait in ['wing','low','long']:
 G=np.loadtxt(trait+'.csv',delimiter=',');s=np.sqrt(np.diag(G)).clip(1e-9)
 R=G/np.outer(s,s);np.fill_diagonal(R,1)
 for scope in ['all','net','mic','independent','min8']:
  keep={'net':e.method=='net','mic':e.method=='mic','min8':e.n>=8}.get(scope,e.n>0)
  g=e[keep];v=np.sqrt(1.06/(g.n.values-3))
  V=np.outer(v,v)*R[np.ix_(keep,keep)] if scope!='independent' else np.diag(v*v)
  B=(g.forest.values[:,None]==g.forest.values).astype(float)
  normal('meta_'+scope,np.arctanh(g[trait].to_numpy()),pd.DataFrame({trait:np.ones(len(g))}),V,B,[.6],.35,g.forest.nunique(),np.tanh)
for sample in ['pooled','gedi','method','slope','net','near','fixed']+sorted([p.stem[:-5] for p in Path('.').glob('omit_*mixed.npz')]):
 for kernel in ['mixed','species','phylo']:
  if sample not in ['pooled','gedi'] and kernel!='mixed':continue
  z=np.load(sample+kernel+'.npz')
  w,D=z['w'],z['D'];n=len(D); h=(np.arange(grid)+.5)/grid
  # h is variance fraction for the shared kernel, Uniform(0,1)
  if sample=="fixed":h=np.array([0.])
  v=1-h[:,None]+h[:,None]*w
  G=D.T@(D[None,:,:]/v[:,:,None])
  P=G[:,1:,1:]+np.eye(D.shape[1]-1)*4
  A=np.linalg.inv(P);mu=(A@G[:,1:,0,None])[:,:,0]
  ss=G[:,0,0]-(G[:,0,1:]*mu).sum(1)
  df=n+4;scale=(ss+.18)/df
  lp=-.5*(np.log(v).sum(1)+np.linalg.slogdet(P)[1]+df*np.log(scale))
  report(sample+'_'+kernel,int(z['info'][0]),z['names'],lp,mu,np.sqrt(scale[:,None]*np.diagonal(A,axis1=1,axis2=2)),h,df)
  if sample in ["method","fixed","slope"]:
   v0=np.zeros(len(z["names"]));v0[list(z["names"]).index("low_by_mosaic")]=1;v0[list(z["names"]).index("wing_by_mosaic")]=-1
   report(sample+"_"+kernel,int(z["info"][0]),["low_minus_wing_interaction"],lp,(mu@v0)[:,None],np.sqrt(scale*((v0@A)@v0))[:,None],h,df)
  if sample in ['method','slope','gedi']:
   for sign in [-1,1]:
    v0=np.zeros(len(mu[0]));v0[1]=1;v0[5]=sign
    report(sample+'_'+kernel,int(z['info'][0]),['low_at_'+str(sign)],lp,(mu@v0)[:,None],np.sqrt(scale*((v0@A)@v0))[:,None],h,df)
f=pd.read_csv('../forest31.csv').set_index('forest')
def forest(tag,g,xs,mode='both',prior=.05,se=True):
 y='sep_both' if mode=='both' else 'sep'
 g=g.dropna(subset=xs+[y]);n=len(g)
 V=pd.read_csv(mode+'.csv',index_col=0).loc[g.index,g.index].values
 if not se:V=V*0
 X=g[xs];X=(X-X.mean())/X.std()
 X.insert(0,'base',1.)
 normal(tag,g[y].values-.30,X,V,np.eye(n),[.15]+[prior]*len(xs),.10,n)
ctrl=['mic','n_both','age_both'];traits=['sound_both','wing_both']
env=['layers','mosaic']
forest('network',f,['mic','n','age_phy'],'full')
forest('structure',f,env+['mic','n','age_phy'],'full')
forest('FD',f,traits+ctrl)
forest('FD20',f.dropna(subset=env),traits+ctrl)
f2=f.drop(columns=env).join(pd.read_csv('../canopy.csv').query('radius==2').set_index('cluster')[env])
for tag,g in [('main',f),('2km',f2),('min5',f[f.n_both>=5]),('equal',f),('wide',f),('tight',f)]:
 forest(tag,g,env+traits+ctrl,prior={'wide':.10,'tight':.025}.get(tag,.05),se=tag!='equal')
 if tag in ['main','2km','wide','tight']:
  g=g.dropna(subset=['sep_both']+env).copy()
  z=g[traits+env];z=(z-z.mean())/z.std()
  for j in traits:g[j+'_x_mosaic']=z[j]*z.mosaic
  forest('int_'+tag,g,env+traits+ctrl+[j+'_x_mosaic' for j in traits],prior={'wide':.10,'tight':.025}.get(tag,.05))
for tag,g in [('inventory',f),('trees',f[f.scope.isin(['tree','tree1'])]),('noBDFFP',f.drop('BDFFP'))]:
 forest(tag,g,['S','ha','dbh'],'full')
for ff in f.dropna(subset=['sep_both','mosaic']).index:forest('drop_'+ff,f.drop(ff),env+traits+ctrl)
o=pd.DataFrame(out,columns=['model','forests','term','lo','median','hi','p_positive','mean_tau_or_h'])
assert np.isfinite(o.iloc[:,3:].values).all()
o.to_csv('posterior.csv',index=False,float_format='%.8g')
print(o.query("model in ['meta_all','pooled_mixed','gedi_mixed','main','FD','inventory','int_main','structure']").round(4).to_string(index=False))

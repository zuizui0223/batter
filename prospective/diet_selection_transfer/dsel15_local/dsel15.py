import pandas as pd,numpy as np,zipfile,sys,hashlib
assert hashlib.sha256(open(sys.argv[1],'rb').read()).hexdigest()=='d4285cb9bdc3643d057e5a0214aa47ec52b9e741df8a84e4e13bde1bd1744c86'
z=zipfile.ZipFile(sys.argv[1])
def read(f,sep=',',**kw):
 return pd.read_csv(z.open(next(n for n in z.namelist() if n.endswith('/'+f))),sep=sep,keep_default_na=False,**kw)
meta=read('community_matrix_metadata.csv')
m=read('guano_MT_comm_matrix.csv',index_col=0)
tax=read('taxonomy_crosswalk.tsv','\t').set_index('Species_Name').loc[m.columns]
from itertools import permutations
assert m.index.is_unique and set(m.index)==set(meta.Sample_ID) and m.isin([0,1]).all().all()
meta=meta.set_index('Sample_ID').loc[m.index]
meta['r']=meta.Sampling_round
meta['c']=meta.Colony
M=meta[meta.Type=='Malaise']
G=meta[(meta.Type=='Guano')&(meta.Guano_Type=='EP')&(meta.c!='WI')]
assert len(M)==370 and len(G)==165
night=M[M.Time_of_Day.isin(['Night','Evening'])]
assert len(night)==185
K=['c','r']
eff=night.groupby(K).Time.agg(['size','nunique'])
eff.to_csv('effort15.tsv',sep='\t')
ok=eff[eff['nunique']==6].index
def valid(d):return d[d.set_index(K).index.isin(ok)]
G,N=valid(G),valid(night)
assert (len(G),len(N),len(ok))==(155,180,17)
assert N.groupby(K+['Site']).Time.nunique().eq(6).all()

from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits
threadpool_limits(limits=1)

tax['Family']=tax.Family.replace('','unassigned_Hymenoptera')
tax['Label']=tax.index
ng,nn=G.groupby(K).size().loc[ok],N.groupby(K).size().loc[ok]
days=valid(M[M.Time_of_Day.isin(['Morning','Afternoon'])])
from itertools import product,combinations
from scipy.special import expit
cs,rs=map(np.array,zip(*ok))
def agg(w,d):
 return w.loc[d.index].groupby([d.c,d.r]).sum().loc[ok].values
Y=(agg(m,G)>0).astype(int)
def features(d):
 out=[]
 for k in ['Order','Family','Genus','Label']:
  key=tax[k]
  w=m.T.groupby(key).max().T.loc[:,key]
  out.append(np.sqrt(agg(w,d)/d.groupby(K).size().loc[ok].values[:,None]))
 return np.stack(out,-1)
X=features(N)
assert np.allclose(X[:,:,-1]**2,agg(m,N)/nn.values[:,None])
def center(x):
 reg=np.stack([x[rs==r].mean(0) for r in rs])
 return reg,x-reg
R,D=center(X)
O=np.stack([X[(rs==r)&(cs!=c)].mean(0) for c,r in ok])
day=center(features(days))[1]
H=np.zeros((*Y.shape,3))
P=np.zeros_like(D)
known=np.zeros_like(Y,bool)
for i,(c,r) in enumerate(ok):
 past=rs<r
 local=past&(cs==c)
 if past.any():
  H[i,:,0]=Y[past].mean(0)
  H[i,:,1]=Y[local].mean(0)
  P[i]=D[local].mean(0)
 H[i,:,2]=ng.iloc[i]/10
 known[i]=(Y[past].sum(0)+X[rs<=r,:,-1].sum(0))>0
def save(rows,name):
 a=pd.DataFrame(rows)
 a.to_csv(name+'15.tsv',sep='\t',index=False)
 return a
scores=[]; pred=[]; swaps=[]; pairs=[]
for r in [5,6,7]:
 ii=np.flatnonzero(rs==r)
 for i,j in combinations(ii,2):
  dy=Y[i]-Y[j]
  dx=X[i,:,-1]-X[j,:,-1]
  pairs.append(dict(round=r,a=cs[i],b=cs[j],same_bat_species=set(cs[[i,j]])=={'BE','FL'},agree=sum(dy*dx>0),oppose=sum(dy*dx<0),tied_trap=sum((dy!=0)&(dx==0))))
 for scale,sl in [('label',slice(-1,None)),('four',slice(None))]:
  def cat(*args):return np.concatenate([H]+[a[:,:,sl] for a in args],axis=2)
  for scope,C in [('all',1),('all',.1),('all',10),('known',1)]:
   sel=known if scope=='known' else np.ones_like(known)
   train=sel&((rs>=3)&(rs<r))[:,None]
   for name,A in dict(other=cat(O),plus=cat(O,X),history=H,regional=cat(R),both=cat(R,D),previous=cat(R,P),adjusted=cat(R,P,D),day=cat(R,day),local=cat(X)).items():
    fit=LogisticRegression(C=C,tol=1e-9,max_iter=500).fit(A[train],Y[train])
    assert fit.n_iter_[0]<500
    for i in ii:
     s=sel[i]
     y=Y[i,s]
     eta=fit.decision_function(A[i,s])
     p=expit(eta)
     def loss(v):return np.logaddexp(0,(1-2*y)*v).mean()
     scores.append(dict(scale=scale,scope=scope,C=C,model=name,colony=cs[i],round=r,loss=loss(eta),brier=np.mean((y-p)**2),AP=average_precision_score(y,p),last_beta=fit.coef_[0,-1]))
     if scope=='all' and C==1 and name in ['both','regional','adjusted','previous']:
      pred.append(pd.DataFrame(dict(scale=scale,model=name,colony=cs[i],round=r,label=m.columns,truth=y,prob=p)))
      if name=='both':
       for j in ii:
        v=eta+(D[j,:,sl]-D[i,:,sl])@fit.coef_[0,-D.shape[-1] if scale=='four' else -1:]
        swaps.append(dict(scale=scale,round=r,colony=cs[i],source=cs[j],loss=loss(v)))
d=save(scores,'scores')
print(save(pairs,'pairs'))
pd.concat(pred).to_csv('predictions15.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
res=[]
for (scale,scope,C),a in d.groupby(['scale','scope','C']):
 t=a.pivot(index=['colony','round'],columns='model',values='loss')
 for b,f in [("history","other"),("other","plus"),('history','regional'),('regional','both'),('previous','adjusted'),('day','both'),('history','local')]:
  for omit in [0,5,6,7]:
   z=t.drop(omit,level=1) if omit else t
   v=z.groupby(level=0).mean()
   res.append(dict(scale=scale,scope=scope,C=C,base=b,model=f,omit=omit,gain=100*(1-v[f].mean()/v[b].mean()),wins=sum(z[f]<z[b]),colonies=sum(v[f]<v[b]),n=len(z)))
g=save(res,'gains')
print(g.query("C==1 and scope=='all' and (omit==0 or base=='regional')").round(4).to_string(index=False))
u=save(swaps,'swaps')
out=[]
for scale,a in u.groupby('scale'):
 z=a.set_index(['round','colony','source']).loss
 sites=[list(cs[rs==r]) for r in [5,6,7]]
 for perm in product(*[permutations(s) for s in sites]):
  vals={c:[] for c in set(cs)}
  for r,ss,pp in zip([5,6,7],sites,perm):
   for c,j in zip(ss,pp):vals[c].append(z[r,c,j])
  out.append(dict(scale=scale,mapping='|'.join('-'.join(p) for p in perm),observed=all(list(p)==s for p,s in zip(perm,sites)),loss=np.mean([np.mean(vals[c]) for c in sorted(vals)])))
v=save(out,'permutations')
for k,q in v.groupby('scale'):
 print(k,sum(q.loss<=q[q.observed].loss.iloc[0]+1e-12),len(q))
# Equal site count, common model trained on all-site means from earlier rounds.
matched=[]
for r in [5,6]:
 ii=np.flatnonzero(rs==r)
 assert len(ii)==3
 for scale,sl in [('label',slice(-1,None)),('four',slice(None))]:
  train=(rs>=3)&(rs<r)
  A=np.concatenate([H,R[:,:,sl]],axis=2)
  fit=LogisticRegression(C=1,tol=1e-9,max_iter=500).fit(A[train].reshape(-1,A.shape[2]),Y[train].ravel())
  for i in ii:
   for j,k in combinations(ii,2):
    B=np.concatenate([H[i],(X[j,:,sl]+X[k,:,sl])/2],axis=1)
    eta=fit.decision_function(B)
    matched.append(dict(scale=scale,colony=cs[i],round=r,sites=cs[j]+'_'+cs[k],includes_local=i in [j,k],bottles=nn.iloc[j]+nn.iloc[k],loss=np.logaddexp(0,(1-2*Y[i])*eta).mean()))
b=save(matched,'matched')
a=b.groupby(['scale','colony','round','includes_local']).loss.mean().unstack()
a.columns=['outside','inside']
a['gain_pct']=100*(1-a.inside/a.outside)
a.to_csv('matched_gain15.tsv',sep='\t')
print(a)
for k,q in a.groupby(level=0):
 print(k,100*(1-q.inside.mean()/q.outside.mean()),sum(q.gain_pct>0))

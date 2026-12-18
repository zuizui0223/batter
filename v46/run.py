"""Out-of-sample shape comparisons for cross-forest concordance."""
from pathlib import Path
import sys,itertools
import numpy as np,pandas as pd
from scipy.special import expit
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parent/'v27'))
from common import clean
u=pd.read_csv(p.parent/'v42/coverage.csv',index_col=0).dropna(subset=['v42'])
ratio=u.groupby('canonical').v42.first()
pairs=['a','b']
def reconstruct(cut=5):
 d=clean[clean.taxon_key.isin(u.index)&(clean.count_total>=cut)].copy()
 d['a']=d.taxon_key.map(u.canonical)
 assert not d.duplicated(['panel_id','a']).any()
 m=d[['panel_id','landscape_id','a','upper_count','count_total']]
 b=m.merge(m,on=['panel_id','landscape_id'],suffixes=['','2'])
 b=b[b.a<b.a2].rename(columns={'a2':'b','landscape_id':'f'})
 b['s']=np.sign(b.upper_count*b.count_total2-b.upper_count2*b.count_total)
 b=b.groupby(pairs+['f'],as_index=False).s.mean()
 b=b[b.s!=0]
 z=b.merge(b,on=pairs,suffixes=['','2'])
 z=z[z.f<z.f2].copy()
 z['y']=(z.s*z.s2>0).astype(float)
 z['x']=abs(z.a.map(ratio)-z.b.map(ratio))
 z['w']=1/z.groupby(pairs).y.transform('size')
 return z.reset_index(drop=True)
def summary(z):
 return z.groupby(pairs,as_index=False).agg(x=('x','first'),y=('y','mean'),n=('y','size'))
z=reconstruct()
h=summary(z)
ref=pd.read_csv(p.parent/'v45/pairs.csv').set_index(pairs)
np.testing.assert_allclose(h.set_index(pairs)[['x','y']],ref[['delta','stable']])
assert len(z)==754 and len(h)==266
widths=[0,.02,.05,.1,.2]
names=['flat','logistic','step','S02','S05','S10','S20','smooth']
def fit(x,y,test,frac=.15,w=None):
 # Equal pair weights unless explicitly perturbed. No held-out predictors in the grid.
 if w is None:w=np.ones(len(x))
 w=w/w.sum()
 order=np.argsort(x);v=x[order];cw=np.cumsum(w[order])[:-1]
 mask=(cw>=frac-1e-10)&(cw<=1-frac+1e-10)&(np.diff(v)>1e-12)
 th=(v[:-1][mask]+v[1:][mask])/2
 assert len(th)>0
 mu=w@y
 pred=[np.full(len(test),mu)]
 X=np.column_stack([np.ones(len(x)),x*10])
 beta=np.array([np.log(mu/(1-mu)),0.])
 for _ in range(40):
    q=expit(X@beta)
    step=np.linalg.solve(X.T@((w*q*(1-q))[:,None]*X)+1e-12*np.eye(2),X.T@(w*(y-q)))
    beta+=step
    if np.max(abs(step))<1e-8:break
 if beta[1]<0:beta[:]=[np.log(mu/(1-mu)),0]
 pred.append(expit(beta[0]+test*10*beta[1]))
 info=[]
 for width in widths:
    def shape(r):return (r>0).astype(float) if not width else expit(r*(2*np.log(9)/width))
    A=shape(x[None,:]-th[:,None])
    a=A@w;aa=(A*A)@w;ay=A@(w*y)
    # Four candidates: interior and the three edges of 0 <= low <= high <= 1.
    slope=(ay-a*mu)/np.maximum(aa-a*a,1e-14)
    low=mu-slope*a
    low0=np.zeros_like(a);one=np.ones_like(a)
    L=np.stack([low,low0,np.clip(1-(1-a-mu+ay)/np.maximum(1-2*a+aa,1e-14),0,1),one*mu])
    U=np.stack([low+slope,np.clip(ay/aa,0,1),one,one*mu])
    D=U-L
    err=w@(y*y)+L*L+D*D*aa+2*L*D*a-2*(L*mu+D*ay)
    err[(L<0)|(U>1)|(D<0)]=np.inf
    j,k=np.unravel_index(err.argmin(),err.shape)
    pred.append(L[j,k]+D[j,k]*shape(test-th[k]))
    info.append([width,th[k],L[j,k],U[j,k],err[j,k],v[:-1][mask][k],v[1:][mask][k]])
 best=1+np.argmin(np.array(info)[1:,4])
 pred.append(pred[2+best])
 return np.array(pred).T,np.array(info),beta
grid=np.linspace(0,.71,711)
pr,profile,beta=fit(h.x.values,h.y.values,grid)
pd.DataFrame(pr,columns=names).assign(delta=grid).to_csv(p/'curves.csv',index=False)
print(profile,beta,flush=True)
pd.DataFrame(profile,columns='width midpoint low high mse left right'.split()).to_csv(p/'fits.csv',index=False)
# Pre-index pair IDs and aggregate forest exclusions before evaluating taxon blocks.
ia=h.a.to_numpy();ib=h.b.to_numpy()
zi=pd.MultiIndex.from_frame(h[pairs]).get_indexer(pd.MultiIndex.from_frame(z[pairs]))
assert (zi>=0).all()
def train(skip):
 keep=~z.f.isin(skip)&~z.f2.isin(skip)
 n=np.bincount(zi[keep],minlength=len(h))
 y=np.bincount(zi[keep],weights=z.y[keep],minlength=len(h))/np.maximum(n,1)
 return n,y
preds=[];diag=[]
for kind,groups in [('species',pairs),('forest',['f','f2']),('joint',['f','f2','a','b'])]:
 P=np.empty((len(z),len(names)))
 cache={}
 for key,ix in z.groupby(groups).indices.items():
    skip=() if kind=='species' else key[:2]
    omit=() if kind=='forest' else key[-2:]
    if skip not in cache:cache[skip]=train(skip)
    n,y=cache[skip]
    ok=(n>0)&~np.isin(ia,omit)&~np.isin(ib,omit)
    assert not ok[zi[ix]].any() or kind=='forest'
    arr,info,_=fit(h.x.values[ok],y[ok],z.x.values[ix])
    P[ix]=arr
    diag.append([kind,'|'.join(key),ok.sum(),info[0,1],info[1+info[1:,4].argmin(),0]])
 assert ((P>=-1e-8)&(P<=1+1e-8)).all()
 b=z[['a','b','f','f2','y','x','w']].copy()
 b[names]=P
 preds.append(b.assign(holdout=kind))
 print(kind,np.average((P-z.y.values[:,None])**2,axis=0,weights=z.w),flush=True)
pd.DataFrame(diag,columns=['holdout','key','train_pairs','step','smooth_width']).to_csv(p/'folds.csv',index=False)
out=pd.concat(preds)
out.to_csv(p/'predictions.csv',index=False)
def stepfit(x,y,w,frac=.15):
    o=np.argsort(x)
    v=x[o];w=w[o]/w.sum()
    mass=w.cumsum()[:-1]
    sums=(w*y[o]).cumsum()
    ok=(mass>=frac-1e-10)&(mass<=1-frac+1e-10)&(np.diff(v)>1e-12)
    L=sums[:-1]/np.maximum(mass,1e-12)
    R=(sums[-1]-sums[:-1])/np.maximum(1-mass,1e-12)
    gain=np.where(ok,mass*(1-mass)*np.maximum(R-L,0)**2,-np.inf)
    k=np.argmax(gain)
    return [(v[k]+v[k+1])/2,L[k],R[k],gain[k]]
def details(kind,key,H,frac=.15):
    return [kind,key,len(H),*stepfit(H.x.values,H.y.values,np.ones(len(H)),frac)]
checks=[details('minimum_fraction',r,h,r) for r in [.05,.1,.15,.2,.25,.3]]
checks.extend([details('minimum_forests',k,h[h.n>=k*(k-1)/2]) for k in [3,4]])
checks.append(details('minimum_count',10,summary(reconstruct(10))))
forests=sorted(set(z.f)|set(z.f2));species=sorted(set(h.a)|set(h.b))
for k in forests:checks.append(details('forest',k,summary(z[(z.f!=k)&(z.f2!=k)])))
for k in species:checks.append(details('species',k,h[(h.a!=k)&(h.b!=k)]))
sens=pd.DataFrame(checks,columns='kind key pairs cut low high gain'.split())
np.testing.assert_allclose(sens.iloc[2][['cut','low','high']].values.astype(float),profile[0,1:4])
sens.to_csv(p/'sensitivity.csv',index=False)
print(sens.head(24).round(4).to_string(index=False))
# Crossed multiplier sensitivity for the split search and losses on fixed held-out predictions.
rng=np.random.default_rng(461218)
a,b=[pd.Index(species).get_indexer(h[k]) for k in pairs]
r,s=[pd.Index(forests).get_indexer(z[k]) for k in ['f','f2']]
loss={k:(g[names].values-g.y.values[:,None])**2 for k,g in out.groupby('holdout')}
reps=[];scores=[]
for k in range(5000):
    S=rng.exponential(size=len(species));F=rng.exponential(size=len(forests))
    weights=F[r]*F[s]
    w=S[a]*S[b]
    total=np.bincount(zi,weights)
    response=np.bincount(zi,weights*z.y.values)/total
    threshold=stepfit(h.x.values,response,w)
    ww=weights*w[zi]/total[zi]
    reps.append(threshold)
    scores.append([ww@ar/ww.sum() for ar in loss.values()])
scores=np.array(scores)
res=[]
for j,(key,L) in enumerate(loss.items()):
    v=z.w.values@L/z.w.sum()
    for m,name in enumerate(names):
        change=scores[:,j,m]-scores[:,j,2]
        res.append([key,name,v[m],v[m]-v[2],*np.quantile(change,[.025,.975]),np.mean(change<0)])
result=pd.DataFrame(res,columns='holdout model brier minus_step reweight_lo reweight_hi fraction_better'.split())
result.to_csv(p/'cv.csv',index=False)
print(result.round(5).to_string(index=False))
sims=pd.DataFrame(reps,columns='cut low high gain'.split())
print(sims.cut.quantile([.025,.1,.25,.5,.75,.9,.975]),(sims.cut<.1).mean())
sims.quantile([.025,.1,.25,.5,.75,.9,.975]).to_csv(p/'reweight.csv')
bins=h.groupby(pd.cut(h.x,[0,.03,.06,.09,.12,.15,.18,.21,.25,.35,1],include_lowest=True),observed=True).agg(n=('x','size'),x=('x','mean'),rate=('y','mean'))
bins.rename_axis('interval').to_csv(p/'bins.csv')
print(bins)

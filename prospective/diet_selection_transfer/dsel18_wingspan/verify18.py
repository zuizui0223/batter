import pandas as pd,numpy as np
from sklearn.linear_model import LogisticRegression
from threadpoolctl import threadpool_limits
threadpool_limits(limits=1)
a=pd.read_table('records18.tsv')
x=a.dropna(subset=['mid']).copy().reset_index(drop=True)
assert len(x)==668 and x.y.sum()==86
v=pd.read_table('predictions18.tsv.gz')
assert np.allclose(v.loss,-np.log(np.where(v.y,v.p,1-v.p)))
assert not v.duplicated(['scope','model','split','c','r','label']).any()
d=v.query("scope=='known' and split=='genus'").merge(x[['label','Genus']].drop_duplicates())
assert d.groupby(['model','Genus']).fold.nunique().eq(1).all()
out=[]
for label,z in [('all',x),('moths',x[~x.Family.isin(['Nymphalidae','Hesperiidae','Lycaenidae','Pieridae','Papilionidae'])])]:
 for width in [0,10,5,2.5]:
  b=z.assign(bin=np.ceil(z.mid/width) if width else 0)
  h=b.groupby(['c','r','bottles','bin']).agg(n=('y','size'),k=('noct','sum'),y=('y','sum'))
  e=h.y*h.k/h.n
  sel=(h.k>0)&(h.k<h.n)&(h.y>0)&(h.y<h.n)
  obs=b.assign(hit=b.y*b.noct).groupby(['c','r','bottles','bin']).hit.sum()
  out.append(dict(scope=label,width=width,obs=obs.sum(),expected=e.sum(),ratio=obs.sum()/e.sum(),info_hits=h.y[sel].sum(),info_obs=obs[sel].sum(),info_exp=e[sel].sum()))
q=pd.DataFrame(out);print(q);q.to_csv('matched18.tsv',sep='\t',index=False)
rng=np.random.default_rng(1801)
x['sq']=x.size10**2
base=['rate','effort'];time=base+['night','early','late']
out=[]
for it in range(50):
 g=rng.permutation(sorted(x.Genus.unique()))
 f=x.Genus.map({k:i%5 for i,k in enumerate(g)}).values
 scores={}
 for name,cols in [('base',base),('time',time),('family',time+['noct']),('size',time+['size10']),('curve',time+['size10','sq']),('both',time+['size10','sq','noct'])]:
  X=x[cols].values;y=x.y.values
  eta=np.zeros(len(x))
  for k in range(5):
   clf=LogisticRegression(C=1,tol=1e-9,max_iter=500).fit(X[f!=k],y[f!=k])
   assert clf.n_iter_[0]<500
   eta[f==k]=clf.decision_function(X[f==k])
  scores[name]=x.assign(loss=np.logaddexp(0,(1-2*y)*eta)).groupby(['c','r']).loss.mean().groupby(level=0).mean().mean()
 for l,h in [('base','time'),('time','family'),('time','size'),('time','curve'),('curve','both'),('family','curve'),('base','curve')]:
  out.append(dict(rep=it,base=l,model=h,gain=100*(1-scores[h]/scores[l])))
p=pd.DataFrame(out);p.to_csv('repeat18.tsv',sep='\t',index=False)
print(p.groupby(['base','model']).gain.agg(['median','min','max',lambda v:(v>0).sum()]))

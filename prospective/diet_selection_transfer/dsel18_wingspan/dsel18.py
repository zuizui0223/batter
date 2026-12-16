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
eff.to_csv('effort18.tsv',sep='\t')
ok=eff[eff['nunique']==6].index
def valid(d):return d[d.set_index(K).index.isin(ok)]
G,N=valid(G),valid(night)
assert (len(G),len(N),len(ok))==(155,180,17)
assert N.groupby(K+['Site']).Time.nunique().eq(6).all()
def agg(d):return m.loc[d.index].groupby([d.c,d.r]).sum().loc[ok]
g=agg(G)
n=agg(N)
assert tax.index.is_unique and tax.index.equals(g.columns)
def save(x,name):
 x=pd.DataFrame(x)
 x.to_csv(name+'18.tsv',sep='\t',index=False)
 return x
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from threadpoolctl import threadpool_limits
threadpool_limits(limits=1)
day=valid(M[M.Time_of_Day.isin(['Morning','Afternoon'])])
assert (day.groupby(K).size().loc[ok]==N.groupby(K).size().loc[ok]).all()
def counts(d):
 return m.loc[d.index].groupby([d.c,d.r]).sum().reindex(ok,fill_value=0)
D=counts(day)
E=counts(N[N.Time.isin(['18-20','20-22'])])
L=counts(N[N.Time.isin(['02-04','04-06'])])
rows=[]
for i,(c,r) in enumerate(ok):
 v=n.loc[c,r]
 x=tax[(v>0)&tax.Order.eq('Lepidoptera')].copy().rename_axis('label')
 x['c']=c;x['r']=r;x['bottles']=v;x['y']=(g.loc[c,r]>0).astype(int)
 x['night']=v/(v+D.loc[c,r])
 x['early']=E.loc[c,r]/v;x['late']=L.loc[c,r]/v
 x['rate']=np.sqrt(v/len(N[(N.c==c)&(N.r==r)]))
 x['effort']=len(G[(G.c==c)&(G.r==r)])/10
 x['noct']=x.Family.eq('Noctuidae').astype(int)
 x['freq']=n.gt(0).sum()
 rows.append(x.reset_index())
a=pd.concat(rows,ignore_index=True)
assert len(a)==708 and a.y.sum()==86 and a.noct.sum()==106
w=pd.read_table('traits18.tsv')
a=a.merge(w,on='label',how='left',validate='many_to_one')
a['mid']=(a.min_mm+a.max_mm)/2
a['size10']=(a.mid-25)/10
save(a,'records')
print(a.groupby(['noct',a.mid.notna()]).agg(names=('label','nunique'),n=('y','size'),hits=('y','sum'),mean=('mid','mean')))
a['sq']=a.size10**2
a['low']=(a.min_mm-25)/10
a['high']=(a.max_mm-25)/10
known=a.dropna(subset=['mid']).copy()
assert w.label.is_unique and w.min_mm.le(w.max_mm).all()
assert a.label.nunique()==277
moth=known[~known.Family.isin(['Hesperiidae','Nymphalidae','Lycaenidae','Pieridae','Papilionidae'])]
bulk=a.copy()
bulk['mid']=bulk.mid.fillna(35)
bulk['size10']=(bulk.mid-25)/10
bulk['sq']=bulk.size10**2
bulk['low']=bulk.low.fillna(1)
bulk['high']=bulk.high.fillna(1)
base=['rate','effort']
time=['night','early','late']
models=dict(base=[],time=time,family=['noct'],TF=time+['noct'],size=['size10'],TS=time+['size10'],TSF=time+['size10','noct'],TQ=time+['size10','sq'],TQF=time+['size10','sq','noct'],TL=time+['low'],TH=time+['high'])
rows=[];betas=[]
for scope,x in [('all',a),('known',known),('uk',known[known.url.str.contains('ukmoths.org.uk')]),('moths',moth),('stress35',bulk),('non_noct',known[known.noct==0]),('noct',known[known.noct==1]),('frequent',known[known.freq>=3]),('overlap',known[known.mid.between(25,45)])]:
 x=x.reset_index(drop=True)
 for name,cols in models.items():
  if scope=='all' and name not in ('base','time','family','TF'):continue
  if scope in ['noct','non_noct'] and 'noct' in cols:continue
  keys=base+cols
  def fit(u):
   fit=LogisticRegression(C=1,max_iter=500,tol=1e-9).fit(u[keys],u.y)
   assert fit.n_iter_[0]<500
   return fit
  f=fit(x)
  betas.append(dict(scope=scope,model=name,n=len(x),species=x.label.nunique(),hits=x.y.sum(),**dict(zip(keys,f.coef_[0]))))
  for split in ['genus','time','colony','family']:
   if split=='family':
    if scope not in ['known','moths','non_noct']:continue
    folds=GroupKFold(5).split(x,groups=x.Family)
   if split=='genus':folds=GroupKFold(5).split(x,groups=x.Genus)
   if split=='time':folds=[(np.where(x.r<r)[0],np.where(x.r==r)[0]) for r in [5,6,7]]
   if split=='colony':folds=GroupKFold(3).split(x,groups=x.c)
   for i,(tr,te) in enumerate(folds):
    train=x.iloc[tr];test=x.iloc[te]
    if split=='family':assert set(train.Family).isdisjoint(test.Family)
    if split=='genus':assert set(train.Genus).isdisjoint(test.Genus)
    if split=='time':assert train.r.max()<test.r.min()
    if split=='colony':assert set(train.c).isdisjoint(test.c)
    eta=fit(train).decision_function(test[keys])
    b=test[['label','c','r','y']].copy()
    b['scope']=scope;b['model']=name;b['split']=split;b['fold']=i;b['p']=1/(1+np.exp(-eta));b['loss']=np.logaddexp(0,(1-2*b.y)*eta);b['brier']=(b.y-b.p)**2
    rows.append(b)
save(betas,'coefficients')
p=pd.concat(rows)
p.to_csv('predictions18.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
s=p.groupby(['scope','split','model','c','r'])[['loss','brier']].mean().reset_index()
save(s,'scores')
out=[]
for (scope,split),d in s.groupby(['scope','split']):
 v=d.pivot(index=['c','r'],columns='model',values='loss')
 z=v.groupby(level=0).mean().mean()
 b=d.groupby(['model','c']).brier.mean().groupby(level=0).mean()
 for l,h in [('base','time'),('time','TF'),('base','size'),('time','TS'),('TF','TSF'),('TS','TSF'),('TQ','TQF'),('time','TQ'),('time','TL'),('time','TH'),('family','TF'),('TF','TQF')]:
  if l in z and h in z:out.append(dict(scope=scope,split=split,base=l,model=h,gain=100*(1-z[h]/z[l]),wins=(v[h]<v[l]).sum(),n=len(v),brier_gain=100*(1-b[h]/b[l])))
q=save(out,'gains')
print(q.query("split=='genus' and (scope=='known' or model in ['TS','TF','TSF'])").round(3).to_string(index=False))

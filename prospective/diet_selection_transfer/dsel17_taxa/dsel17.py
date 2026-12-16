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
eff.to_csv('effort17.tsv',sep='\t')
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
 x.to_csv(name+'17.tsv',sep='\t',index=False)
 return x
data=[]
for (c,r),v in n.iterrows():
 b=N[(N.c==c)&(N.r==r)].sort_values(['Site','Time'])
 w=m.loc[b.index].values
 assert np.array_equal(w.sum(0),v)
 t=tax.copy().rename_axis('Species_Name')
 t['c']=c;t['r']=r;t['bottles']=v;t['guano']=g.loc[c,r]
 t['pattern']=(2**np.arange(len(b)))@w
 t['regional']=n.loc[(slice(None),r),:].sum()
 t['history']=(g.loc[(slice(None),slice(None,r-1)),:]>0).sum()
 t['sites']=len(b)//6
 data.append(t.reset_index())
a=pd.concat(data,ignore_index=True)
a['positive']=(a.guano>0).astype(int)
a['seen']=(a.history>0).astype(int)
a['overlap']=((a.bottles>0)&(a.guano>0)).astype(int)
a['trapped']=(a.bottles>0).astype(int)
save(a.groupby('Order')[['guano','positive','trapped','overlap']].sum().reset_index(),'coverage')
a=a[a.Class=='Insecta'].copy()
a['lep']=a.Order.eq('Lepidoptera').astype(int)
save(a[(a.bottles>0)|(a.guano>0)],'records')
local=a[a.bottles>0]
def assess(d,cols=['bottles'],target='lep'):
 z=d.assign(hit=d[target]*d.positive).groupby(['c','r']+cols).agg(n=('positive','size'),k=(target,'sum'),y=('positive','sum'),obs=('hit','sum')).reset_index()
 z['exp']=z.y*z.k/z.n
 z['informative']=(z.k>0)&(z.k<z.n)&(z.y>0)&(z.y<z.n)
 z['mh_num']=z.obs*(z.n-z.k)/z.n
 z['mh_den']=(z.y-z.obs)*z.k/z.n
 return z
def report(z):
 q=z.groupby(['c','r'])[['obs','exp']].sum()
 p=z[z.informative]
 return dict(candidates=z.n.sum(),target=z.k.sum(),positives=z.y.sum(),obs=z.obs.sum(),expected=z.exp.sum(),ratio=z.obs.sum()/z.exp.sum() if z.exp.sum() else np.nan,MH_RR=z.mh_num.sum()/z.mh_den.sum() if z.mh_den.sum() else np.nan,above=(q.obs>q.exp+1e-9).sum(),below=(q.obs<q.exp-1e-9).sum(),n=len(q),informative_hits=p.y.sum(),informative_strata=len(p))
z=save(assess(local),'strata')
save(z.groupby(['c','r'])[['n','k','y','obs','exp']].sum().reset_index(),'contexts')
summ=[]
def test(tag,d,cols=['bottles']):
 summ.append(dict(test=tag,**report(assess(d,cols))))
test('local',local)
test('same_bottles_exact_ids',local,['pattern'])
test('past_guano_binary',local,['bottles','seen'])
test('past_guano_count',local,['bottles','history'])
test('new_to_guano',local[local.seen==0])
test('regional',a[a.regional>0],['regional'])
test('single_bottle',local[local.bottles==1])
test('multiple_bottles',local[local.bottles>=2])
test('late_rounds',local[local.r>=5])
test('two_sites',local[local.sites==2])
test('no_diptera',local[local.Order!='Diptera'])
for c,q in local.groupby('c'):
 test(c,q);test('omit_'+c,local[local.c!=c])
for r in sorted(local.r.unique()):test('omit_R'+str(r),local[local.r!=r])
lep=local[local.lep==1]
top=lep.groupby('Species_Name').positive.sum().sort_values(ascending=False,kind='stable')
families=lep.groupby('Family').positive.sum().sort_values(ascending=False)
for n0 in [1,5,10]:test('omit_top_'+str(n0),local[~local.Species_Name.isin(top.index[:n0])])
for f in families.index:test('omit_family_'+f,local[local.Family!=f])
save(top.rename('hits').reset_index(),'lep_species')
s=save(summ,'sensitivity')
print(s.head(17).round(3).to_string(index=False))
print(s.iloc[23:29][['test','obs','expected','ratio','above']])
for d,col,file in [(local,'Order','orders'),(lep,'Family','families')]:
 tab=save([dict(taxon=k,**report(assess(d.assign(focal=(d[col]==k).astype(int)),target='focal'))) for k in sorted(d[col].unique())],file)
 print(tab.sort_values('obs',ascending=False).head(10).round(2).to_string(index=False))
print(a[['positive','overlap']].sum(),top.gt(0).sum())
test('exact_ids_and_seen',local,['pattern','seen'])
test('omit_top_ties',local[~local.Species_Name.isin(top[top>=3].index)])
test('local_plus_regional',local,['bottles','regional'])
save(summ,'sensitivity')
print(pd.DataFrame(summ).tail(3))
# Preserve the whole record for each candidate name and shuffle group membership
# only within equal numbers of trap-positive contexts.
rng=np.random.default_rng(1701)
def shuffle(d,col,k,match):
 x=d.copy()
 x['res']=x.positive-x.groupby(['c','r',match]).positive.transform('mean')
 x['member']=x[col].eq(k)
 b=x.groupby('Species_Name').agg(res=('res','sum'),member=('member','first'),freq=('positive','size'))
 obs=b.loc[b.member,'res'].sum()
 null=np.zeros(19999)
 movable=0
 for _,h in b.groupby('freq'):
  l=int(h.member.sum())
  if not l:continue
  if l==len(h):
   null+=h.res.sum()
   continue
  movable+=l
  for i in range(0,len(null),250):
   sub=null[i:i+250]
   idx=np.argpartition(rng.random((len(sub),len(h))),l-1,axis=1)[:,:l]
   sub+=h.res.values[idx].sum(1)
 return dict(taxon=k,match=match,n_names=len(b),members=b.member.sum(),movable=movable,obs=obs,null_mean=null.mean(),q025=np.quantile(null,.025),q975=np.quantile(null,.975),upper=(1+sum(null>=obs-1e-10))/(1+len(null)),lower=(1+sum(null<=obs+1e-10))/(1+len(null)))
print(save([shuffle(d,col,k,match) for d,col,k in [(local,'Order','Lepidoptera'),(local,'Order','Diptera'),(lep,'Family','Noctuidae')] for match in ['bottles','pattern']],'shuffle').to_string(index=False))
for col,k,d in [('Family','Noctuidae',lep),('Order','Diptera',local)]:
 o=[]
 for tag,x in list(d.groupby('c'))+[('exact',d),('late',d[d.r>=5]),('new',d[d.seen==0]),('omit_top',d[~d.Species_Name.isin(top[top>=3].index)])]:
  o.append(dict(tag=tag,**report(assess(x.assign(focal=(x[col]==k).astype(int)),['pattern'] if tag=='exact' else ['bottles'],'focal'))))
 print(save(o,k)[['tag','obs','expected','ratio','above','below']])
from sklearn.linear_model import LogisticRegression
from threadpoolctl import threadpool_limits
threadpool_limits(limits=1)
# Incremental prediction, using only information available up to the focal round.
a['rate']=np.sqrt(a.bottles/(6*a.sites))
a['past']=a.history/a.r.map(lambda r:sum(j<r for _,j in ok))
a['effort']=G.groupby(K).size().reindex(pd.MultiIndex.from_frame(a[['c','r']])).to_numpy()/10
a['noct']=a.Family.eq('Noctuidae').astype(int)
a['dip']=a.Order.eq('Diptera').astype(int)
res=[]
for scope,x in [('trapped',a[a.trapped==1]),('all',a),('untrapped',a[a.trapped==0])]:
 for r in [5,6,7]:
  train=x[(x.r<r)&(x.r>=3)]
  for name,add in [('base',[]),('lep',['lep']),('family',['lep','noct']),('three',['lep','noct','dip'])]:
   keys=['rate','past','effort']+add
   fit=LogisticRegression(C=1,tol=1e-9,max_iter=500).fit(train[keys],train.positive)
   assert fit.n_iter_[0]<500
   for c,w in x[x.r==r].groupby('c'):
    score=fit.decision_function(w[keys])
    res.append(dict(scope=scope,r=r,c=c,model=name,n=len(w),hits=w.positive.sum(),loss=np.logaddexp(0,(1-2*w.positive)*score).mean(),brier=np.mean((w.positive-fit.predict_proba(w[keys])[:,1])**2)))
p=save(res,'forecast')
out=[]
for scope,w in p.groupby('scope'):
 v=w.pivot(index=['c','r'],columns='model',values='loss')
 z=v.groupby(level=0).mean().mean()
 for b,k in [('base','lep'),('lep','family'),('family','three'),('base','three')]:
  out.append(dict(scope=scope,base=b,model=k,gain=100*(1-z[k]/z[b]),wins=sum(v[k]<v[b]),n=len(v)))
print(save(out,'forecast_gain'))

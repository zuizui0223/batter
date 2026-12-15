import zipfile,pandas as pd,numpy as np,re,sys,hashlib
z=zipfile.ZipFile(sys.argv[1])
def read(f,sep='\t',**kw):
 return pd.read_csv(z.open(next(n for n in z.namelist() if n.endswith('/'+f))),sep=sep,keep_default_na=False,**kw)
def support(k):
 return read(k+'_context_support.tsv').query("setting=='primary'").assign(id=lambda d:d.sample_ids.str.split(';')).explode('id')
s=support('source').query('eligible')
t=support('target')
g=read('guano_MT_comm_matrix.csv',',',index_col=0).loc[s.id]
a=read('Metabarcoding_sequences_with_sampling_information_and_taxonomic_ID.csv',';').query("Diet=='Yes' and Dataset=='PooledStool'").rename(columns={'Sample_name':'id','ID_MOTU':'label'})
a=a[a.id.isin(t.id)].drop_duplicates(['id','label'])
assert hashlib.sha256(open(sys.argv[1],'rb').read()).hexdigest()=='d4285cb9bdc3643d057e5a0214aa47ec52b9e741df8a84e4e13bde1bd1744c86'
i,j=np.where(g.values>0)
h=pd.DataFrame(dict(id=g.index[i],label=g.columns[j])).merge(read('taxonomy_crosswalk.tsv').rename(columns={'Species_Name':'label'})[['label','Order','Family','Class']],validate='m:1')
def join(x,m,time,area):
 y=x[['id','label','Family','Order','Class']].merge(m[['id','species','colony',time]],validate='m:1').rename(columns={time:'time'})
 y['area']=area
 return y
x=pd.concat([join(h,s,'round','DE'),join(a,t,'date','Geneva')],ignore_index=True)
assert len(h)==1006 and len(a)==1586 and len(x)==2592
unknown=x.Family.str.lower().isin(['','na','n/a','nan','none','unknown','unassigned'])
x.loc[unknown,'Family']='UNASSIGNED|'+x.Class+'|'+x.Order
x['Genus']=x.label.str.split().str[0]
x['resolved']=x.label.str.fullmatch('[A-Z][a-z]+ [a-z]+(?:-[a-z]+)*') & ~x.label.str.endswith((' sp',' spp',' indet'))

from itertools import combinations
orders=['Araneae','Opiliones','Lithobiomorpha','Isopoda']
K=['area','species','colony','time']
x['hit']=x.Order.isin(orders)
x[x.hit].groupby(['Order','label','area','species']).size().rename('count').to_csv('labels.tsv',sep='\t')
assert not x.duplicated(['area','id','label']).any()
rows=[];perm=[];loo=[];pairs=[];times=[]
def summarize(mode,y,groups):
 y=y.copy()
 y['hit']=y.Order.isin(groups)
 by=y.groupby(K+['id']).hit.agg(['size','sum','max'])
 by['sample_share']=by['sum']/by['size']
 w=by.groupby(level=[0,1,2,3]).agg(n=('size','size'),hits=('sum','sum'),total=('size','sum'),freq=('max','mean'),sample_share=('sample_share','mean'))
 w['share']=w.hits/w.total
 if mode=='main':
  assert len(w)==95 and w.hits.sum()==93
  w.to_csv('contexts.tsv',sep='\t')
 co=w.groupby(level=[0,1,2])[['share','freq','sample_share']].mean()
 if mode=='main':co.to_csv('colonies.tsv',sep='\t')
 for area,d in co.groupby(level=0):
  A,B=[g.droplevel([0,1]) for _,g in d.groupby(level=1)]
  a,b=A.share.mean(),B.share.mean()
  v=w.loc[area]
  for j,g in v.groupby(level=0):
   i=by.loc[(area,j)]
   h=d.loc[(area,j)]
   rows.append([mode,area,j,len(h),len(g),len(i),i['max'].sum(),g.hits.sum(),g.total.sum(),h.share.mean(),h.freq.mean(),h.sample_share.mean(),a-b])
  if mode!='main':continue
  for group in combinations(d.index.get_level_values(2),len(A)):
   sel=d.index.get_level_values(2).isin(group)
   perm.append([area,','.join(group),d.share[sel].mean()-d.share[~sel].mean()])
  for k in list(A.index)+list(B.index):
   loo.append([area,k,A.share.drop(k,errors='ignore').mean()-B.share.drop(k,errors='ignore').mean()])
  for l in A.index:
   for r in B.index:
    z1=v.xs(l,level=1).droplevel(0).share
    z2=v.xs(r,level=1).droplevel(0).share
    delta=(z1-z2).dropna()
    pairs.append([area,l,r,len(delta),delta.mean()])
  for k,f in v.groupby(level=2):
   u,b=f.groupby(level=0).share.mean()
   times.append([area,k,u,b,u-b])
summarize('main',x,orders)
for k in orders:
 summarize('omit_'+k,x,[o for o in orders if o!=k])
 summarize(k,x,[k])
for m1,q in [('binomial',x.resolved),('no_moths',x.Order!='Lepidoptera'),('no_noctuids',x.Family!='Noctuidae')]:
 summarize(m1,x[q],orders)
def save(name,rs,fields):
 f=pd.DataFrame(rs,columns=fields.split())
 f.to_csv(name+'.tsv',sep='\t',index=False)
 return f
shared=x[x.hit].groupby('label').area.nunique().loc[lambda d:d==2].index
print(shared)
summarize('unique_only',x[~x.label.isin(shared)],orders)
summarize('common_orders',x,['Araneae','Isopoda'])
summarize('without_peak',x[~x.time.isin([7,'B','C'])],orders)
summarize('summer_autumn',x[~x.time.isin(list('ABCD'))],orders)
blanks=set(read('Metabarcoding_sequences_with_sampling_information_and_taxonomic_ID.csv',';').query("Dataset=='Blank' and Diet=='Yes'").ID_MOTU)
print('blank overlap',blanks & set(x[x.hit].label))
summarize('no_blank',x[~x.label.isin(blanks)],orders)
r=save('summary',rows,'mode area species colonies rounds samples positive hits total share freq sample_share diff')
print(r.iloc[:4].to_string(index=False))
print(r.groupby(['mode','area'])['diff'].first().unstack())
for n,rs,f in [('pairs',pairs,'area a b n diff'),('times',times,'area time a b diff'),('loo',loo,'area omit diff'),('perm',perm,'area group diff')]:
 d=save(n,rs,f)
 print(n,d.groupby('area')['diff'].agg(['min','max','size',lambda s:(s>0).sum()]))
# England: published row marginals, Table 1, auri then austr
uk=np.array([[1,1,1,1,1],[1,0,0,0,0]])
N=np.array([24,28])
save('England',[[k,m,*v,v.max()/m,min(1,v.sum()/m)] for k,m,v in zip(['auritus','austriacus'],N,uk)],'species n P_scaber Porcellio_sp Anyphaenidae_unknown A_accentuata M_segmentata lower upper')

print(r.tail(20).groupby(['mode','area'])['diff'].first().unstack())
# Random labels matched on regional detection and total frequency bands
frame=x[x.resolved]
names=frame[frame.hit].label.unique()
rng=np.random.default_rng(121611)
result=[]
for key,dat in [('all',frame),('non_lep',frame[frame.Order!='Lepidoptera'])]:
 m=dat.groupby(K+['label']).size().unstack(fill_value=0)
 trend=m.div(m.sum(axis=1),axis=0).groupby(level=[0,1,2]).mean().groupby(level=[0,1]).mean()
 A,B,C,D=trend.values
 delta=np.array([A-B,C-D])
 index=m.columns.isin(names)
 count=m.groupby(level=0).sum().values
 strata=(count[0]>0).astype(int)+2*(count[1]>0)+4*np.floor(np.log2(count.sum(0))).astype(int)
 sims=np.zeros((19999,2))
 for k in np.unique(strata[index]):
  idx=np.flatnonzero(strata==k)
  n=index[idx].sum()
  take=rng.random((len(sims),len(idx))).argsort(axis=1)[:,:n]
  sims+=delta[:,idx[take]].sum(axis=2).T
 obs=delta[:,index].sum(axis=1)
 for j in range(2):
  result.append([key,['DE','Geneva'][j],obs[j],*np.quantile(sims[:,j],[.025,.5,.975]),(1+(sims[:,j]>=obs[j]).sum())/20000])
 print(key,'both exceed',(1+np.all(sims>=obs,axis=1).sum())/20000)
print(save('reference',result,'base area diff lo median hi tail'))


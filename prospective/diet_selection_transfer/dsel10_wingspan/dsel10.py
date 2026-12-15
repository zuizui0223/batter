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
x.groupby(['area','species','resolved']).size().to_csv('coverage.tsv',sep='\t')
x.loc[~x.resolved].groupby(['label','Family','Order','Class']).size().to_csv('excluded.tsv',sep='\t')
ranks=['Order','Family','Genus','label']
strict=x[x.resolved].copy()
bad=set()
for k in [2,3]:
 bad.update(strict.loc[strict[ranks[k]].isin(strict.groupby(ranks[k]).Family.nunique().loc[lambda a:a>1].index),'Genus'])
print('ambiguous genera',bad)

assert strict.label.nunique()==565
lep=strict.query("Order=='Lepidoptera'")
freq=lep.label.value_counts()

traits=pd.read_table('wingspan.tsv').set_index('label')
assert set(traits.index)==set(freq[freq>=12].index)-{'Agrochola lunosa'}
m=strict.groupby(['area','species','colony','time','label']).size().unstack(fill_value=0)
p=m.div(m.sum(axis=1),axis=0).groupby(level=[0,1,2]).mean().groupby(level=[0,1]).mean()
assert p.shape==(4,565)
rng=np.random.default_rng(1216)
B=9999
rows=[]
def calc(tag,u,v,groups,strata):
 _,g=np.unique(groups,return_inverse=True)
 ix=[np.where(strata==k)[0] for k in np.unique(strata)]
 def score(idx):
  a,b=[np.bincount(g,weights=w[idx]) for w in (u,v)]
  norm=np.linalg.norm(a)*np.linalg.norm(b)
  return a@b/norm if norm else np.nan
 idx=np.arange(len(u))
 obs=score(idx)
 sim=[]
 for i in range(B):
  for j in ix: idx[j]=rng.permutation(j)
  sim.append(score(idx))
 sim=np.array(sim)
 assert np.isfinite(sim).all()
 rows.append([tag,len(g),len(set(g)),obs,*np.quantile(sim,[.025,.5,.975]),(1+sum(sim>=obs))/(1+B)])
def contrasts(p):
 a,b,c,d=p.values
 return b-a,d-c,(a+b>0).astype(int)+2*(c+d>0)
u,v,st=contrasts(p)
for r in ['Order','Family','Genus']:
 tax=strict.groupby(['area','label'])[r].first().unstack(0).loc[p.columns]
 assert (strict.groupby(['area','label'])[r].nunique()==1).all()
 # Permute paired species contrasts only within identical regional presence patterns.
 codes=np.unique(tax.values.astype(str),return_inverse=True)[1].reshape(tax.shape)
 idx=np.arange(len(u))
 def taxscore(i):
  a=np.bincount(codes[:,0],weights=u[i],minlength=codes.max()+1)
  b=np.bincount(codes[:,1],weights=v[i],minlength=codes.max()+1)
  return a@b/(np.linalg.norm(a)*np.linalg.norm(b))
 obs=taxscore(idx)
 ii=[np.where(st==j)[0] for j in [1,2,3]]
 sims=[]
 for k in range(B):
  for j in ii:idx[j]=rng.permutation(j)
  sims.append(taxscore(idx))
 rows.append([r,len(u),len(set(codes.flatten()))-int(tax.isna().any().any()),obs,*np.quantile(sims,[.025,.5,.975]),(1+sum(np.array(sims)>=obs))/(1+B)])

traits['mid']=(traits.min_mm+traits.max_mm)/2
p.T.set_axis(['_'.join(e) for e in p.index],axis=1).join(traits).to_csv('lookup.tsv',sep='\t')
q=p[traits.index]
cov=q.sum(axis=1)
q=q.div(cov,axis=0)
means=pd.DataFrame({'coverage':cov,'mid':q@traits.mid,'low':q@traits.min_mm,'high':q@traits.max_mm})
means.to_csv('means.tsv',sep='\t')
print(means, freq[traits.index].sum())
for tag,sub in [('panel',q),('shared',q.loc[:,(q.values[:2].sum(0)>0)&(q.values[2:].sum(0)>0)]),('no_pronuba',q.drop(columns='Noctua pronuba'))]:
 sub=sub.div(sub.sum(axis=1),axis=0)
 u,v,st=contrasts(sub)
 print(tag,u@v/(np.linalg.norm(u)*np.linalg.norm(v)))
 for col in (['mid','min_mm','max_mm'] if tag=='panel' else ['mid']):
  w=traits.loc[sub.columns,col].values
  calc(tag+'_'+col,u,v,np.digitize(w,[30,35,40,45,50]),st)
  if col=='mid':
   calc(tag+'_quartile',u,v,pd.qcut(w,4,labels=False,duplicates='drop'),st)
   calc(tag+'_unrestricted',u,v,np.digitize(w,[30,35,40,45,50]),np.zeros_like(st))
   print('delta mm',u@w,v@w)
r=pd.DataFrame(rows,columns='test n groups observed q025 median q975 tail'.split())
r.to_csv('null.tsv',sep='\t',index=False)
print(r.round(4).to_string(index=False))

for tag,frame in [('full',strict),('minusN',strict[strict.Family!='Noctuidae']),('matched',strict[strict.label.isin(traits.index)])]:
 if tag=='matched':f=q
 else:
  cm=frame.groupby(['area','species','colony','time','label']).size().unstack(fill_value=0)
  assert len(cm)==95
  f=cm.div(cm.sum(axis=1),axis=0).groupby(level=[0,1,2]).mean().groupby(level=[0,1]).mean()
 u,v,st=contrasts(f)
 tax=frame.groupby(['area','label']).Family.first().unstack(0).loc[f.columns]
 codes=np.unique(tax.values.astype(str),return_inverse=True)[1].reshape(tax.shape)
 idx=np.arange(len(u))
 obs=taxscore(idx)
 order=frame.groupby(['area','label']).Order.first().unstack(0).loc[f.columns].fillna('-').agg('|'.join,axis=1).values
 for mode,keys in [('support',st),('within_order',order)]:
  ii=[np.where(keys==j)[0] for j in np.unique(keys) if (keys==j).sum()>1]
  sims=np.array([])
  vals=[]
  for k in range(B):
   perm=np.arange(len(u))
   for j in ii:perm[j]=rng.permutation(j)
   vals.append(taxscore(perm))
  sims=np.array(vals)
  rows.append([tag+'_'+mode,len(u),len(set(codes.flatten()))-int(tax.isna().any().any()),obs,*np.quantile(sims,[.025,.5,.975]),(1+sum(sims>=obs))/(1+B)])
r=pd.DataFrame(rows,columns=r.columns)
r.to_csv('null.tsv',sep='\t',index=False)
print(r.tail(6).round(4).to_string(index=False))

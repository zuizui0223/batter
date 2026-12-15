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
def cos(a,b):
 return a@b/(np.linalg.norm(a)*np.linalg.norm(b))
import itertools as it
rows=[];details=[];loss=[];splits=[]
for name,y in [('all',x),('strict',strict),('consistent',strict[~strict.Genus.isin(bad)]),('no_Noctuidae',strict[strict.Family!='Noctuidae']),('pooled',strict),('Lepidoptera',strict[strict.Order=='Lepidoptera'])]:
 for rank in ranks[:2] if name=='all' else (ranks[1:] if name=='Lepidoptera' else ranks):
  key=['area','species','colony','time']
  counts=y.groupby(key+[rank]).size().unstack(fill_value=0)
  m=counts.div(counts.sum(axis=1),axis=0)
  col=m.groupby(level=[0,1,2]).mean()
  avg=col.groupby(level=[0,1]).mean()
  if name=='pooled':
   avg=counts.groupby(level=[0,1]).sum()
   avg=avg.div(avg.sum(axis=1),axis=0)
  def diff(w):
   return (w.loc['Plecotus austriacus']-w.loc['Plecotus auritus']).values
  u,v=[diff(avg.loc[k]) for k in ['DE','Geneva']]
  shared=(avg.loc['DE'].sum().values>0)&(avg.loc['Geneva'].sum().values>0)
  rows.append([name,rank,len(y),len(counts),len(u),sum(shared),cos(u,v),cos(u[shared],v[shared]),sum(u*v>0),sum(u*v<0)])
  if name=='strict':
   assert len(counts)==95
   for region in ['DE','Geneva']:
    w=col.loc[region]
    au,astri=[q.droplevel(0) for _,q in w.groupby(level=0)]
    assert len(astri)==2
    for group in it.combinations(au.index,len(au)//2):
     i,j=astri.values
     p=i-au.loc[list(group)].mean().values
     q=j-au.drop(index=list(group)).mean().values
     splits.append([rank,region,','.join(group),astri.index[0],cos(p,q)])
     if len(au)%2:
      splits.append([rank,region,','.join(group),astri.index[1],cos(j-au.loc[list(group)].mean().values,i-au.drop(index=list(group)).mean().values)])
   for c in col.index:
    w=col.drop(index=[c]).groupby(level=[0,1]).mean()
    loss.append([rank,c[2],cos(diff(w.loc['DE']),diff(w.loc['Geneva']))])
   for label,p,q in zip(avg.columns,u,v):details.append([rank,label,p,q,p*q])
def save(data,header,file):
 f=pd.DataFrame(data,columns=header.split())
 f.to_csv(file+'.tsv',sep='\t',index=False)
 return f
res=save(rows,'set rank n contexts union shared cosine shared_cos same opposite','summary')
print(res.iloc[:6].round(4))
save(details,'rank taxon DE Geneva product','contrast')
save(loss,'rank omit cosine','leave_one')

sp=save(splits,'rank region auritus_subset austriacus_subset cosine','splits')
print(sp.groupby(['region','rank']).cosine.agg(['min','median','max']))


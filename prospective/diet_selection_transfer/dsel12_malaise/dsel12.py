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
eff.to_csv('effort.tsv',sep='\t')
ok=eff[eff['nunique']==6].index
def valid(d):return d[d.set_index(K).index.isin(ok)]
G,N=valid(G),valid(night)
assert (len(G),len(N),len(ok))==(155,180,17)
assert N.groupby(K+['Site']).Time.nunique().eq(6).all()
def share(d,mask,mode):
 v=m.loc[d.index,mask]
 a=v.loc[:,tax.loc[v.columns,'Order']=='Lepidoptera']
 def totals(w):
  return w.groupby([d.c,d.r]).sum()
 if mode=='union':
  return totals(a).gt(0).sum(axis=1)/totals(v).gt(0).sum(axis=1)
 if mode=='sample':
  return (a.sum(axis=1)/v.sum(axis=1)).groupby([d.c,d.r]).mean()
 return totals(a).sum(axis=1)/totals(v).sum(axis=1)
def make(tag):
 mask=tax.Family.ne('Noctuidae') if tag=='exclude_Noctuidae' else tax.Order.notna()
 D=N
 if tag=='fixed_site':D=N[N.Site.isin(['BF','FH','NG'])]
 if tag in ['Night','Evening']:D=N[N.Time_of_Day==tag]
 if tag=='24h':D=valid(M)
 if tag=='day':D=valid(M[M.Time_of_Day.isin(['Morning','Afternoon'])])
 if tag=='trap_list':mask=m.loc[N.index].sum()>0
 f=pd.DataFrame({'guano':share(G,mask,tag),'trap':share(D,mask,tag)})
 if tag!='fixed_site':assert not f.isna().any().any()
 f['gap']=f.guano-f.trap
 return f
summary=[];details=[];allrows=[]
for tag in ['primary','fixed_site','union','sample','24h','day','Evening','Night','exclude_Noctuidae','trap_list']:
 f=make(tag)
 if tag=='fixed_site':f=f.loc[f.index.get_level_values('r')<=6]
 allrows.append(f.reset_index().assign(mode=tag))
 bal=f.loc[f.index.get_level_values('r')<=6]
 assert len(bal)==15
 for r,w in bal.groupby(level=1):
  w=w.droplevel(1)
  a=w.loc[['BE','FL']].mean()
  b=w.loc['NP']
  details.append([tag,r,*a,*b,*(a-b)])
 for k in ['BE','FL','both']:
  w=bal.groupby(level=0).mean()
  a=w.loc[['BE','FL']].mean() if k=='both' else w.loc[k]
  b=w.loc['NP']
  summary.append([tag,k,*a,*b,*(a-b)])
cols='A_diet A_trap A_gap B_diet B_trap B_gap delta_diet delta_trap delta_gap'.split()
def save(rows,idx,name):
 d=pd.DataFrame(rows,columns=['mode',idx]+cols)
 d.to_csv(name+'.tsv',sep='\t',index=False)
 return d
print(save(summary,'colony','comparison').query("colony=='both' or mode=='primary'").round(4).to_string(index=False))
print(save(details,'round','rounds').head().round(4))
pd.concat(allrows).to_csv('contexts12.tsv',sep='\t',index=False)
f=make('primary')
print(f.round(3))
for k,w in f.groupby(level=0): print(k,w.guano.corr(w.trap))
def center(d,twoway):
 a=d-d.groupby(level=0).transform('mean')
 if twoway:a=a-a.groupby(level=1).transform('mean')
 return a
def score(d,twoway):
 v=center(d,twoway)
 return v.guano.corr(v.trap),v.guano.dot(v.trap)/v.trap.dot(v.trap)
b=f.loc[f.index.get_level_values('r')<=6]
print('corr',score(f,False),score(b,False),score(b,True))

print('balanced counts',sum(G.r<7),sum(N.r<7))
stats=[]
for name,frame in [('17',f),('15',b)]+[('omit_'+str(r),b.drop(r,level=1)) for r in range(2,7)]+[('drop_'+str(k),f.drop([k])) for k in f.index]:
 for tw in ([False] if len(frame) in [16,17] else [False,True]):
  stats.append([name,tw,*score(frame,tw)])
pd.DataFrame(stats,columns=['subset','round_adjusted','r','slope']).to_csv('time_checks.tsv',sep='\t',index=False)
logs=[]
def contrast(w):
 return w.loc[['BE','FL']].mean()-w.loc['NP']
for tag in ['primary','fixed_site','Night','Evening','exclude_Noctuidae']:
 d=make(tag).loc[b.index,['guano','trap']]
 assert ((d>0)&(d<1)).all().all()
 d=np.log(d/(1-d))
 out=d.guano-d.trap
 print(tag,contrast(out.groupby(level=0).mean()),np.exp(contrast(out.groupby(level=0).mean())))
 for rr,val in out.unstack().apply(contrast).items():logs.append([tag,rr,val,np.exp(val)])
# fixed reference site per colony, if available for every balanced round
print(N[N.r<=6].groupby('Site').r.nunique())
print('gap pairs',b.gap.unstack().loc[['BE','FL']]-b.gap.unstack().loc['NP'])

pd.DataFrame(logs,columns=['mode','round','log_odds_difference','odds_ratio']).to_csv('odds.tsv',sep='\t',index=False)

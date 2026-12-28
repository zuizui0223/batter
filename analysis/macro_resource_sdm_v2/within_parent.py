"""Pre-fit secondary test of resource ranking within the same coarse geographic cell."""
from pathlib import Path
import numpy as np,pandas as pd,json
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
P=Path(__file__).parent;ROOT=P.parents[1];V1=P.parent/'macro_resource_sdm_v1'
c=pd.read_csv(P/'analysis_cells.csv').set_index('cell')
prey=pd.read_csv(P/'prey_candidates.csv').set_index('taxonID').sort_index()
cnt=pd.read_csv(P/'prey_cell_counts.csv.gz').pivot(index='cell',columns='taxonID',values='records').loc[c.index,prey.index]
A=cnt.gt(0).astype(float);L=np.log1p(cnt)
diet=pd.read_csv(P/'diet_links.csv');b=pd.read_csv(P/'bat_cell_records.csv')
Y=b[b.cell.isin(c.index)].pivot(index='cell',columns='accepted_key',values='records').reindex(c.index).fillna(0).gt(0)
E=['size_center','forest_center','dispersal_center'];F=['bio1','bio4','bio5','bio6','bio12','bio15']
t=pd.read_csv(ROOT/'analysis/prey_functional_traits_v1/trait_predictions.csv.gz');t=t[(t.cohort=='primary')&(t.group=='genus')&t.endpoint.isin(E)&t.model.isin(['mean','joint'])]
profiles=t.pivot(index=['bat','model'],columns='endpoint',values='prediction')[E].dropna()
oracle=t[t.model=='joint'].pivot(index='bat',columns='endpoint',values='actual')[E].dropna()
old=pd.read_csv(V1/'species_eligibility.csv').query("status=='eligible'")
fixed=old.bat;tfixed=set(old[old.trait_panel].bat)
R=np.column_stack([np.log1p(c.fine_prey_records),c.fine_prey_richness])
Xc=c[F].to_numpy()
def relative(matrix,profile):
 cols=[]
 for ep in E:
  v=prey[ep].dropna();orders=prey.loc[v.index,'order'];weights=[];scores=[]
  for o in sorted(orders.unique()):
   vo=v[orders==o]
   if len(vo)<3 or not vo.std()>0:continue
   w=np.exp(-.5*((vo-profile[ep])/v.std())**2);w/=w.mean()
   sub=matrix[vo.index]
   scores.append((sub.to_numpy()@w.to_numpy()+3)/(sub.sum(axis=1).to_numpy()+3)-1);weights.append(len(vo))
  cols.append(np.average(scores,axis=0,weights=weights))
 return np.column_stack(cols)
def exact_rel(matrix,keys):
 out=np.zeros(len(c))
 for o,wt in prey.loc[keys,'order'].value_counts(normalize=True).items():
  k=prey.index[prey.order==o];k1=k.intersection(keys)
  out+=wt*((matrix[k1].sum(axis=1).to_numpy()*len(k)/len(k1)+3)/(matrix[k].sum(axis=1).to_numpy()+3)-1)
 return out
pred=[];support=[];pairs_total=0
for bat in fixed:
 if bat not in Y:continue
 y=Y[bat].to_numpy()
 keys=sorted(set(diet.loc[diet.accepted_key==bat,'taxonID'])&set(prey.index))
 if len(keys)<3:continue
 pairs=[]
 for parent,sub in c.groupby('parent'):
  ix=c.index.get_indexer(sub.index);ix1=ix[y[ix]];ix0=ix[~y[ix]]
  for i in ix1:
   for j in ix0:pairs.append([parent,c.block.iloc[i],i,j])
 q=pd.DataFrame(pairs,columns=['parent','block','i','j'])
 if q.empty:continue
 q['w']=1/q.groupby('parent').parent.transform('size')
 pairs_total+=len(q)
 support.append([bat,len(q),q.parent.nunique(),q.block.nunique()])
 order=sum(A[prey.index[prey.order==o]].mean(axis=1).to_numpy()*w for o,w in prey.loc[keys,'order'].value_counts(normalize=True).items())
 models={'exact':{'climate':np.empty((len(c),0)),'reporting':R,'orders':np.column_stack([R,order]),'exact':np.column_stack([R,order,A[keys].mean(axis=1)]),'conditional_inc':np.column_stack([R,exact_rel(A,keys)]),'conditional_logcount':np.column_stack([R,exact_rel(L,keys)])}}
 if bat in tfixed and bat in oracle.index and (bat,'mean') in profiles.index and (bat,'joint') in profiles.index:
  pr={'mean':profiles.loc[(bat,'mean')],'joint':profiles.loc[(bat,'joint')],'oracle':oracle.loc[bat]}
  for panel,matrix in [('trait_inc',A),('trait_logcount',L)]:
   models[panel]={'reporting':R,**{m:np.column_stack([R,relative(matrix,v)]) for m,v in pr.items()}}
 for block in sorted(q.block.unique()):
  train=q[q.block.ne(block)];test=q[q.block.eq(block)]
  if train.parent.nunique()<5:continue
  # covariate transforms from training-block child cells only
  ct=c.block.ne(block).to_numpy();z=StandardScaler().fit(Xc[ct]).transform(Xc);cl=np.column_stack([z,z*z])
  for panel,fs in models.items():
   for name,features in fs.items():
    X=np.column_stack([cl,features]);X=StandardScaler().fit(X[ct]).transform(X)
    d=X[train.i]-X[train.j]
    fit=LogisticRegression(C=1,solver='lbfgs',fit_intercept=False,max_iter=1000).fit(np.vstack([d,-d]),np.r_[np.ones(len(d)),np.zeros(len(d))],sample_weight=np.r_[train.w.to_numpy()/2,train.w.to_numpy()/2])
    prob=fit.predict_proba(X[test.i]-X[test.j])[:,1]
    for r,p in zip(test.itertuples(),prob):pred.append([panel,bat,r.parent,r.block,c.index[r.i],c.index[r.j],name,float(p)])
p=pd.DataFrame(pred,columns=['panel','bat','parent','block','positive','background','model','p'])
p['loss']=-np.log(p.p.clip(1e-9,1-1e-9));p['accuracy']=np.where(p.p==.5,.5,(p.p>.5).astype(float))
assert not p.duplicated(['panel','bat','positive','background','model']).any()
assert p.groupby(['panel','bat','positive','background']).model.nunique().eq(p.panel.map({'exact':6,'trait_inc':4,'trait_logcount':4}).groupby([p.panel,p.bat,p.positive,p.background]).first()).all()
p.to_csv(P/'within_parent_predictions.csv.gz',index=False,float_format='%.10g',compression={'method':'gzip','mtime':0})
pd.DataFrame(support,columns=['bat','discordant_pairs','mixed_parents','blocks']).to_csv(P/'within_parent_support.csv',index=False)
s=p.groupby(['panel','bat','parent','block','model']).agg(loss=('loss','mean'),accuracy=('accuracy','mean'),pairs=('p','size')).reset_index()
ss=s.groupby(['panel','bat','model']).agg(loss=('loss','mean'),accuracy=('accuracy','mean'),parents=('parent','size'),pairs=('pairs','sum')).reset_index()
ss.to_csv(P/'within_parent_species_scores.csv',index=False)
o=ss.groupby(['panel','model']).agg(n_species=('bat','nunique'),n_species_parents=('parents','sum'),n_pairs=('pairs','sum'),loss=('loss','mean'),accuracy=('accuracy','mean')).reset_index()
o.to_csv(P/'within_parent_model_scores.csv',index=False)
g=[]
for panel,base,alt in [('exact','climate','reporting'),('exact','reporting','orders'),('exact','orders','exact'),('exact','reporting','exact'),('exact','reporting','conditional_inc'),('exact','reporting','conditional_logcount'),('trait_inc','mean','joint'),('trait_inc','reporting','joint'),('trait_inc','mean','oracle'),('trait_logcount','mean','joint'),('trait_logcount','reporting','joint'),('trait_logcount','mean','oracle')]:
 a=ss[(ss.panel==panel)&(ss.model==base)].set_index('bat');b_=ss[(ss.panel==panel)&(ss.model==alt)].set_index('bat');assert a.index.equals(b_.index)
 gain=a.loss-b_.loss
 g.append([panel,base,alt,len(gain),int((gain>0).sum()),gain.mean(),(b_.accuracy-a.accuracy).mean()])
pd.DataFrame(g,columns=['panel','base','added','n_species','positive_species','delta_loss','delta_accuracy']).to_csv(P/'within_parent_gains.csv',index=False)
print(o.to_string(index=False));print('all possible fixed species discordant pairs',pairs_total,'held rows',len(p))

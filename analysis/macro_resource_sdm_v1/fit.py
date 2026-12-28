from pathlib import Path
import json
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score
P=Path(__file__).parent
ROOT=P.parents[1]
F=['bio1','bio4','bio5','bio6','bio12','bio15']
E=['size_center','forest_center','dispersal_center']
c=pd.read_csv(P/'climate_cells.csv').dropna(subset=F)
prey=pd.read_csv(P/'prey_candidates.csv').set_index('taxonID').sort_index()
d=pd.read_csv(P/'diet_links.csv')
b=pd.read_csv(P/'bat_cell_records.csv')
q=pd.read_csv(P/'prey_cell_counts.csv.gz')
assert not q.duplicated(['cell','taxonID']).any()
assert q.groupby('cell').size().eq(len(prey)).all()
cnt=q.pivot(index='cell',columns='taxonID',values='records').reindex(columns=prey.index)
c=c[c.cell.isin(cnt.index)].sort_values('cell').set_index('cell')
cnt=cnt.loc[c.index];A=(cnt>0).astype(float)
c['block']=(np.floor(c.x/8)*8).astype(int).astype(str)+'_'+(np.floor(c.y/8)*8).astype(int).astype(str)
c['prey_records']=cnt.sum(axis=1)
c['prey_richness']=A.sum(axis=1)
assert c.index.is_unique
assert len(c)>=80 and c.block.nunique()>=10
b=b[b.cell.isin(c.index)]
Y=b.pivot(index='cell',columns='accepted_key',values='records').reindex(c.index).fillna(0).gt(0).astype(int)
Xp=c[F].to_numpy()
R=np.column_stack([np.log1p(c.prey_records),c.prey_richness])
t=pd.read_csv(ROOT/'analysis/prey_functional_traits_v1/trait_predictions.csv.gz')
t=t[(t.cohort=='primary')&(t.group=='genus')&t.endpoint.isin(E)&t.model.isin(['mean','joint'])]
profiles=t.pivot(index=['bat','model'],columns='endpoint',values='prediction')[E].dropna()
oracle=t[t.model=='joint'].pivot(index='bat',columns='endpoint',values='actual')[E].dropna()
separate={}
for bat in profiles.index.get_level_values('bat').unique():
 if (bat,'mean') in profiles.index and (bat,'joint') in profiles.index and bat in oracle.index:
  separate[bat]={'mean':profiles.loc[(bat,'mean')],'joint':profiles.loc[(bat,'joint')],'oracle':oracle.loc[bat]}
def sim(profile):
 cols=[]
 for ep in E:
  v=prey[ep].dropna()
  assert len(v)>10 and v.std()>0
  w=np.exp(-.5*((v-profile[ep])/v.std())**2)
  w=w/w.sum()
  cols.append(A[v.index].to_numpy()@w.to_numpy())
 return np.column_stack(cols)
# construct feature matrices without using bat occurrence outcomes
preds=[]; audits=[]; statuses=[]; resource_rows=[]
for bat in sorted(Y.columns):
 y=Y[bat].to_numpy()
 keys=sorted(set(d.loc[d.accepted_key==bat,'taxonID'])&set(prey.index))
 if len(keys)<3 or min(y.sum(),len(y)-y.sum())<10:
  statuses.append([bat,int(y.sum()),len(keys),'ineligible',False]);continue
 status=bat in separate
 statuses.append([bat,int(y.sum()),len(keys),'eligible',status])
 focal=A[keys].mean(axis=1).to_numpy()
 ow=prey.loc[keys,'order'].value_counts(normalize=True)
 order=sum(A[prey.index[prey.order==o]].mean(axis=1).to_numpy()*w for o,w in ow.items())
 featuresets={'exact':{'climate':np.empty((len(c),0)),'reporting':R,'orders':np.column_stack([R,order]),'exact':np.column_stack([R,order,focal])}}
 if status:
  featuresets['trait']={'reporting':R,**{nm:np.column_stack([R,sim(pr)]) for nm,pr in separate[bat].items()}}
 for i,cell in enumerate(c.index):
  resource_rows.append([bat,cell,y[i],focal[i],order[i]])
 for block in sorted(c.block.unique()):
  test=(c.block==block).to_numpy();train=~test
  yn=y[train]
  if min(yn.sum(),len(yn)-yn.sum())<5:continue
  # standardize climate using only training data, then add its squares
  z=StandardScaler().fit(Xp[train]).transform(Xp)
  climate=np.column_stack([z,z*z])
  audits.append([bat,block,int(train.sum()),int(test.sum()),int(yn.sum()),int(y[test].sum())])
  for panel,fs in featuresets.items():
   for model,U in fs.items():
    X=np.column_stack([climate,U]);X=StandardScaler().fit(X[train]).transform(X)
    fit=LogisticRegression(C=1,solver='lbfgs',max_iter=1500).fit(X[train],yn)
    phat=fit.predict_proba(X[test])[:,1]
    for cell,truth,prob in zip(c.index[test],y[test],phat):
     preds.append([panel,bat,block,cell,model,int(truth),float(prob)])
p=pd.DataFrame(preds,columns=['panel','bat','block','cell','model','y','p'])
p['logloss']=-(p.y*np.log(p.p.clip(1e-9,1-1e-9))+(1-p.y)*np.log((1-p.p).clip(1e-9,1-1e-9)))
p['brier']=(p.p-p.y)**2
p.to_csv(P/'held_predictions.csv.gz',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(audits,columns=['bat','block','train_cells','test_cells','train_positive','test_positive']).to_csv(P/'fold_audit.csv',index=False)
pd.DataFrame(statuses,columns=['bat','positive_cells','prey_taxa','status','trait_panel']).to_csv(P/'species_eligibility.csv',index=False)
pd.DataFrame(resource_rows,columns=['bat','cell','y','exact_resource','order_resource']).to_csv(P/'resource_scores.csv.gz',index=False,compression={'method':'gzip','mtime':0})
c.to_csv(P/'analysis_cells.csv')
# equal species macro summaries
scores=p.groupby(['panel','bat','model']).agg(logloss=('logloss','mean'),brier=('brier','mean'),n=('y','size'),positive=('y','sum')).reset_index()
auc=p.groupby(['panel','bat','model']).apply(lambda z:roc_auc_score(z.y,z.p) if z.y.nunique()==2 else np.nan,include_groups=False).rename('auc').reset_index()
scores=scores.merge(auc,on=['panel','bat','model'])
scores.to_csv(P/'species_scores.csv',index=False)
overall=scores.groupby(['panel','model']).agg(n_species=('bat','nunique'),n_rows=('n','sum'),logloss=('logloss','mean'),brier=('brier','mean'),auc=('auc','mean')).reset_index()
overall.to_csv(P/'model_scores.csv',index=False)
comparisons=[('exact','climate','reporting'),('exact','reporting','orders'),('exact','orders','exact'),('exact','climate','exact'),('trait','reporting','mean'),('trait','mean','joint'),('trait','reporting','joint'),('trait','mean','oracle')]
gains=[];rng=np.random.default_rng(20261228)
for panel,base,alt in comparisons:
 s=scores[scores.panel==panel].set_index(['bat','model'])
 a=s.xs(base,level='model');b_=s.xs(alt,level='model');assert a.index.equals(b_.index)
 gain=a.logloss-b_.logloss
 z=p[(p.panel==panel)&p.model.isin([base,alt])].pivot(index=['bat','block','cell'],columns='model',values='logloss').dropna()
 z['gain']=z[base]-z[alt]
 # Resample entire geographic blocks (same multiplicity all species);
 # use equal species mean for each replicate. Descriptive, not independent fold inference.
 gb=z.reset_index().groupby(['bat','block']).gain.agg(['sum','count'])
 bs=gb['sum'].unstack(fill_value=0);bn=gb['count'].unstack(fill_value=0)
 draws=rng.multinomial(bs.shape[1],np.repeat(1/bs.shape[1],bs.shape[1]),size=2000)
 num=draws@bs.to_numpy().T;den=draws@bn.to_numpy().T
 vals=np.nanmean(np.divide(num,den,out=np.full_like(num,np.nan,dtype=float),where=den>0),axis=1)
 gains.append({'panel':panel,'base':base,'added':alt,'n_species':len(gain),'positive_species':int((gain>0).sum()),'delta_logloss':float(gain.mean()),'block_boot_lwr':float(np.quantile(vals,.025)),'block_boot_upr':float(np.quantile(vals,.975)),'delta_auc':float((b_.auc-a.auc).mean()),'delta_brier':float((a.brier-b_.brier).mean())})
g=pd.DataFrame(gains);g.to_csv(P/'gains.csv',index=False)
summary={'cells':len(c),'blocks':c.block.nunique(),'bat_records':int(c.bat_records.sum()),'candidate_prey':len(prey),'documented_prey':int(A.any().sum()),'prey_occurrence_cell_count_sum':int(cnt.sum().sum()),'prey_presence_cell_pairs':int(A.sum().sum()),'trait_candidates':{ep:int(prey[ep].notna().sum()) for ep in E},'models':overall.to_dict('records'),'comparisons':g.to_dict('records')}
(P/'summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))

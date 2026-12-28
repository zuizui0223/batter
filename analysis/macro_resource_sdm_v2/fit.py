"""Frozen v2: child-grid replication, paired grain comparison, and resource-composition scores."""
from pathlib import Path
import json
import numpy as np,pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score
P=Path(__file__).parent; ROOT=P.parents[1]; V1=P.parent/'macro_resource_sdm_v1'
F=['bio1','bio4','bio5','bio6','bio12','bio15']
E=['size_center','forest_center','dispersal_center']
prey=pd.read_csv(P/'prey_candidates.csv').set_index('taxonID').sort_index()
assert prey.equals(pd.read_csv(V1/'prey_candidates.csv').set_index('taxonID').sort_index())
diet=pd.read_csv(P/'diet_links.csv'); bat=pd.read_csv(P/'bat_cell_records.csv')
coarse=pd.read_csv(V1/'analysis_cells.csv').set_index('cell')
c=pd.read_csv(P/'climate_cells.csv').dropna(subset=F).sort_values('cell').set_index('cell')
c['parent']=(np.floor(c.x/2)*2).astype(int).astype(str)+'_'+(np.floor(c.y/2)*2).astype(int).astype(str)
c['block']=(np.floor(c.x/8)*8).astype(int).astype(str)+'_'+(np.floor(c.y/8)*8).astype(int).astype(str)
def count(p):
 q=pd.read_csv(p/'prey_cell_counts.csv.gz')
 assert not q.duplicated(['cell','taxonID']).any()
 assert q.groupby('cell').size().eq(len(prey)).all()
 return q.pivot(index='cell',columns='taxonID',values='records').reindex(columns=prey.index)
nf=count(P); nc=count(V1)
c=c[c.index.isin(nf.index)&c.parent.isin(nc.index)&c.parent.isin(coarse.index)]
assert len(c)>=200 and c.block.nunique()>=10
nf=nf.loc[c.index];nc=nc.loc[c.parent].set_axis(c.index)
assert (c.block==coarse.loc[c.parent,'block'].set_axis(c.index)).all()
A={'fine':nf.gt(0).astype(float),'coarse':nc.gt(0).astype(float)}
L={'fine':np.log1p(nf),'coarse':np.log1p(nc)}
for nm,n in [('fine',nf),('coarse',nc)]:
 c[nm+'_prey_records']=n.sum(axis=1)
 c[nm+'_prey_richness']=A[nm].sum(axis=1)
RP={nm:np.column_stack([np.log1p(c[nm+'_prey_records']),c[nm+'_prey_richness']]) for nm in A}
R=np.column_stack([RP['fine'],RP['coarse']])
Y=bat[bat.cell.isin(c.index)].pivot(index='cell',columns='accepted_key',values='records').reindex(c.index).fillna(0).gt(0).astype(int)
Xc=c[F].to_numpy()
t=pd.read_csv(ROOT/'analysis/prey_functional_traits_v1/trait_predictions.csv.gz')
t=t[(t.cohort=='primary')&(t.group=='genus')&t.endpoint.isin(E)&t.model.isin(['mean','joint'])]
profiles=t.pivot(index=['bat','model'],columns='endpoint',values='prediction')[E].dropna()
oracle=t[t.model=='joint'].pivot(index='bat',columns='endpoint',values='actual')[E].dropna()
separate={}
for b in profiles.index.get_level_values('bat').unique():
 if (b,'mean') in profiles.index and (b,'joint') in profiles.index and b in oracle.index:
  separate[b]={'mean':profiles.loc[(b,'mean')],'joint':profiles.loc[(b,'joint')],'oracle':oracle.loc[b]}
old=pd.read_csv(V1/'species_eligibility.csv')
fixed=set(old.query("status=='eligible'").bat);fixed_trait=set(old.query("status=='eligible' and trait_panel==True").bat)
def raw(matrix,profile):
 cols=[]
 for ep in E:
  v=prey[ep].dropna();w=np.exp(-.5*((v-profile[ep])/v.std())**2);w/=w.sum()
  cols.append(matrix[v.index].to_numpy()@w.to_numpy())
 return np.column_stack(cols)
def relative(matrix,profile):
 cols=[]
 for ep in E:
  v=prey[ep].dropna();orders=prey.loc[v.index,'order'];weights=[];scores=[]
  for o in sorted(orders.unique()):
   vo=v[orders==o]
   if len(vo)<3 or not vo.std()>0:continue
   w=np.exp(-.5*((vo-profile[ep])/v.std())**2);w/=w.mean()
   sub=matrix[vo.index]
   scores.append(((sub.to_numpy()@w.to_numpy()+3)/(sub.sum(axis=1).to_numpy()+3)-1))
   weights.append(len(vo))
  assert len(weights)>0
  cols.append(np.average(scores,axis=0,weights=weights))
 return np.column_stack(cols)
def exact(matrix,keys):
 focal=matrix[keys].mean(axis=1).to_numpy()
 ow=prey.loc[keys,'order'].value_counts(normalize=True)
 order=sum(matrix[prey.index[prey.order==o]].mean(axis=1).to_numpy()*w for o,w in ow.items())
 return order,focal
def exact_rel(matrix,keys):
 # Within-order enrichment of known prey: candidate count / diet count normalized indicator.
 ow=prey.loc[keys,'order'].value_counts(normalize=True)
 out=np.zeros(len(c))
 for o,wt in ow.items():
  k=prey.index[prey.order==o];k1=k.intersection(keys)
  sub=matrix[k]
  out+=wt*((matrix[k1].sum(axis=1).to_numpy()*len(k)/len(k1)+3)/(sub.sum(axis=1).to_numpy()+3)-1)
 return out
def corr(x,y):
 return float(np.corrcoef(x,y)[0,1]) if np.std(x)>0 and np.std(y)>0 else np.nan
preds=[];folds=[];eligible=[];diagnostics=[];resources=[]
for b in sorted(Y.columns):
 y=Y[b].to_numpy();keys=sorted(set(diet.loc[diet.accepted_key==b,'taxonID'])&set(prey.index))
 ok=len(keys)>=3 and min(y.sum(),len(y)-y.sum())>=10; tc=b in separate
 eligible.append([b,int(y.sum()),len(keys),ok,tc,b in fixed,b in fixed_trait])
 if not ok:continue
 ex={k:exact(a,keys) for k,a in A.items()}
 panels={'rep_exact':{'climate':np.empty((len(c),0)),'reporting':RP['fine'],'orders':np.column_stack([RP['fine'],ex['fine'][0]]),'exact':np.column_stack([RP['fine'],*ex['fine']])},
 'paired_exact':{'reporting':R,**{f'{k}_orders':np.column_stack([R,e[0]]) for k,e in ex.items()},**{f'{k}_exact':np.column_stack([R,*e]) for k,e in ex.items()}},
 'conditional_exact':{'reporting':R,**{f'{k}_inc':np.column_stack([R,exact_rel(a,keys)]) for k,a in A.items()},**{f'{k}_logcount':np.column_stack([R,exact_rel(a,keys)]) for k,a in L.items()}}}
 for k in A:
  ri,rl=exact_rel(A[k],keys),exact_rel(L[k],keys)
  for i,cell in enumerate(c.index):resources.append([b,cell,k,y[i],ex[k][0][i],ex[k][1][i],ri[i],rl[i]])
 if tc:
  pr=separate[b]
  maps={'raw':{k:{m:raw(a,v) for m,v in pr.items()} for k,a in A.items()},
   'conditional_incidence':{k:{m:relative(a,v) for m,v in pr.items()} for k,a in A.items()},
   'conditional_logcount':{k:{m:relative(a,v) for m,v in pr.items()} for k,a in L.items()}}
  panels['rep_trait']={'reporting':RP['fine'],**{m:np.column_stack([RP['fine'],a]) for m,a in maps['raw']['fine'].items()}}
  for method,bygrain in maps.items():
   name='paired_trait_raw' if method=='raw' else method
   panels[name]={'reporting':R,**{f'{k}_{nm}':np.column_stack([R,arr]) for k,models in bygrain.items() for nm,arr in models.items()}}
   for k,models in bygrain.items():
    for j,ep in enumerate(E):
     joint,mean,known=models['joint'][:,j],models['mean'][:,j],models['oracle'][:,j]
     diagnostics.append([b,method,k,ep,corr(joint,mean),corr(joint,c[k+'_prey_richness']),float(np.mean(np.abs(joint-mean))),float(np.std(joint)),corr(joint,known)])
 for block in sorted(c.block.unique()):
  test=c.block.eq(block).to_numpy();train=~test
  if min(y[train].sum(),len(y[train])-y[train].sum())<5:continue
  z=StandardScaler().fit(Xc[train]).transform(Xc)
  climate=np.column_stack([z,z*z])
  folds.append([b,block,int(train.sum()),int(test.sum()),int(y[train].sum()),int(y[test].sum())])
  for panel,models in panels.items():
   for model,U in models.items():
    X=np.column_stack([climate,U]);sc=StandardScaler().fit(X[train]);X=sc.transform(X)
    ph=LogisticRegression(C=1,solver='lbfgs',max_iter=1500).fit(X[train],y[train]).predict_proba(X[test])[:,1]
    preds.extend((panel,b,block,cell,model,int(t),float(p)) for cell,t,p in zip(c.index[test],y[test],ph))
 print('fit',b,'positive',int(y.sum()),'prey',len(keys),flush=True)
p=pd.DataFrame(preds,columns=['panel','bat','block','cell','model','y','p'])
p['logloss']=-(p.y*np.log(p.p.clip(1e-9,1-1e-9))+(1-p.y)*np.log((1-p.p).clip(1e-9,1-1e-9)))
p['brier']=(p.p-p.y)**2
for panel,pp in p.groupby('panel'):
 pp[['panel','bat','block','cell','model','y','p']].to_csv(P/f'held_predictions_{panel}.csv.gz',index=False,float_format='%.17g',compression={'method':'gzip','mtime':0})
pd.DataFrame(folds,columns=['bat','block','train_cells','test_cells','train_positive','test_positive']).to_csv(P/'fold_audit.csv',index=False)
pd.DataFrame(eligible,columns=['bat','positive_cells','prey_taxa','eligible','trait_available','v1_fixed','v1_trait_fixed']).to_csv(P/'species_eligibility.csv',index=False)
ds=pd.DataFrame(diagnostics,columns=['bat','method','grain','endpoint','joint_mean_cor','joint_richness_cor','joint_mean_absdiff','joint_sd','joint_oracle_cor'])
ds.to_csv(P/'trait_surface_diagnostics.csv',index=False)
pd.DataFrame(resources,columns=['bat','cell','grain','y','order','exact','conditional_inc','conditional_logcount']).to_csv(P/'resource_scores.csv.gz',index=False,float_format='%.17g',compression={'method':'gzip','mtime':0})
c.to_csv(P/'analysis_cells.csv')
scores=p.groupby(['panel','bat','model']).agg(logloss=('logloss','mean'),brier=('brier','mean'),n=('y','size'),positive=('y','sum')).reset_index()
scores['auc']=p.groupby(['panel','bat','model']).apply(lambda g:roc_auc_score(g.y,g.p) if g.y.nunique()==2 else np.nan,include_groups=False).values
scores.to_csv(P/'species_scores.csv',index=False)
overall=[];gains=[];rng=np.random.default_rng(20261228)
comp={'rep_exact':[('climate','reporting'),('reporting','orders'),('orders','exact'),('climate','exact')],
 'paired_exact':[('reporting','coarse_exact'),('reporting','fine_exact'),('coarse_orders','fine_orders'),('coarse_exact','fine_exact'),('fine_orders','fine_exact')],
 'conditional_exact':[('reporting','fine_inc'),('coarse_inc','fine_inc'),('reporting','fine_logcount'),('coarse_logcount','fine_logcount')],
 'rep_trait':[('reporting','mean'),('mean','joint'),('reporting','joint'),('mean','oracle')]}
for panel in ['paired_trait_raw','conditional_incidence','conditional_logcount']:
 comp[panel]=[('coarse_mean','coarse_joint'),('fine_mean','fine_joint'),('coarse_joint','fine_joint'),('coarse_mean','fine_mean'),('reporting','fine_joint'),('reporting','fine_mean'),('fine_mean','fine_oracle'),('coarse_oracle','fine_oracle')]
for panel,comparisons in comp.items():
 for cohort in ['fixed','expanded']:
  fp=fixed_trait if panel in ['rep_trait','paired_trait_raw','conditional_incidence','conditional_logcount'] else fixed
  s=scores[scores.panel.eq(panel)]
  if cohort=='fixed':s=s[s.bat.isin(fp)]
  q=p[p.panel.eq(panel)&p.bat.isin(s.bat)]
  for m,x in s.groupby('model'):
   overall.append([panel,cohort,m,x.bat.nunique(),int(x.n.sum()),x.logloss.mean(),x.brier.mean(),x.auc.mean()])
  for base,alt in comparisons:
   a=s[s.model.eq(base)].set_index('bat');b_=s[s.model.eq(alt)].set_index('bat')
   assert a.index.equals(b_.index)
   gain=a.logloss-b_.logloss
   z=q[q.model.isin([base,alt])].pivot(index=['bat','block','cell'],columns='model',values='logloss').dropna()
   z['gain']=z[base]-z[alt];gb=z.reset_index().groupby(['bat','block']).gain.agg(['sum','count'])
   bs=gb['sum'].unstack(fill_value=0);bn=gb['count'].unstack(fill_value=0)
   draws=rng.multinomial(bs.shape[1],np.repeat(1/bs.shape[1],bs.shape[1]),size=2000)
   num=draws@bs.to_numpy().T;den=draws@bn.to_numpy().T
   vals=np.nanmean(np.divide(num,den,out=np.full_like(num,np.nan,dtype=float),where=den>0),axis=1)
   gains.append([panel,cohort,base,alt,len(gain),int((gain>0).sum()),gain.mean(),np.quantile(vals,.025),np.quantile(vals,.975),(b_.auc-a.auc).mean(),(a.brier-b_.brier).mean()])
o=pd.DataFrame(overall,columns=['panel','cohort','model','n_species','n_rows','logloss','brier','auc']);o.to_csv(P/'model_scores.csv',index=False)
g=pd.DataFrame(gains,columns=['panel','cohort','base','added','n_species','positive_species','delta_logloss','block_boot_lwr','block_boot_upr','delta_auc','delta_brier']);g.to_csv(P/'gains.csv',index=False)
dc=ds[ds.bat.isin(fixed_trait)].groupby(['method','grain'])[['joint_mean_cor','joint_richness_cor','joint_mean_absdiff','joint_sd','joint_oracle_cor']].median().reset_index()
dc.to_csv(P/'trait_surface_summary.csv',index=False)
summary={'cells':len(c),'coarse_parents':c.parent.nunique(),'blocks':c.block.nunique(),'bat_records':int(c.bat_records.sum()),'candidate_prey':len(prey),'documented_prey':int(A['fine'].any().sum()),'prey_occurrence_cell_count_sum':int(nf.sum().sum()),'prey_presence_cell_pairs':int(A['fine'].sum().sum()),'fine_presence_fraction':float(A['fine'].to_numpy().mean()),'coarse_presence_fraction_on_same_child_support':float(A['coarse'].to_numpy().mean()),'fine_median_taxon_coverage':float(A['fine'].mean(axis=0).median()),'fine_taxa_over_80pct':int((A['fine'].mean(axis=0)>=.8).sum()),'diagnostic':dc.to_dict('records'),'n_held_predictions':len(p)}
(P/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))

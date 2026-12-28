"""Post-result diagnostic, not a confirmatory model.
Count-relative reporting proxy (not abundance) and portfolio spatial collinearity.
"""
from pathlib import Path
import numpy as np,pandas as pd,json
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score
P=Path(__file__).parent;ROOT=P.parents[1]
c=pd.read_csv(P/'analysis_cells.csv').set_index('cell')
prey=pd.read_csv(P/'prey_candidates.csv').set_index('taxonID').sort_index()
cnt=pd.read_csv(P/'prey_cell_counts.csv.gz').pivot(index='cell',columns='taxonID',values='records').loc[c.index,prey.index]
A=cnt.gt(0).astype(float)
L=np.log1p(cnt)
# Center log reporting within taxonomic order and cell (removes shared order reporting, not taxon-specific detection).
Lrel=L.copy()
for o in prey.order.unique():
 k=prey.index[prey.order==o]
 Lrel[k]=L[k].sub(L[k].mean(axis=1),axis=0)
d=pd.read_csv(P/'diet_links.csv')
elig=pd.read_csv(P/'species_eligibility.csv').query("status=='eligible'")
p=pd.read_csv(P/'held_predictions.csv.gz')
fcols=['bio1','bio4','bio5','bio6','bio12','bio15'];E=['size_center','forest_center','dispersal_center']
t=pd.read_csv(ROOT/'analysis/prey_functional_traits_v1/trait_predictions.csv.gz')
t=t[(t.cohort=='primary')&(t.group=='genus')&t.endpoint.isin(E)&t.model.isin(['mean','joint'])]
prof=t.pivot(index=['bat','model'],columns='endpoint',values='prediction')[E]
def sim(matrix,ep,a):
 v=prey[ep].dropna();w=np.exp(-.5*((v-a)/v.std())**2);w/=w.sum()
 return matrix[v.index]@w
rows=[];preds=[]
base=p.query("panel=='exact' and model=='orders'")
for bat in elig.bat:
 keys=sorted(set(d.loc[d.accepted_key==bat,'taxonID'])&set(prey.index))
 ow=prey.loc[keys,'order'].value_counts(normalize=True)
 f=A[keys].mean(axis=1)
 order=sum(A[prey.index[prey.order==o]].mean(axis=1)*w for o,w in ow.items())
 rel=Lrel[keys].mean(axis=1)
 for ep in E:
  if (bat,'joint') not in prof.index or (bat,'mean') not in prof.index:continue
  a,b=prof.loc[(bat,'joint'),ep],prof.loc[(bat,'mean'),ep]
  if not np.isfinite(a+b):continue
  x,y=sim(A,ep,a),sim(A,ep,b)
  xx,yy=sim(Lrel,ep,a),sim(Lrel,ep,b)
  rows.append({'bat':bat,'endpoint':ep,'joint_mean_presence_cor':x.corr(y),'joint_mean_relative_reporting_cor':xx.corr(yy),'joint_mean_absdiff':float((x-y).abs().mean()),'presence_richness_cor':x.corr(c.prey_richness)})
 # Same held block and common base model + compositional count proxy
 y=base[base.bat==bat].set_index('cell').loc[c.index,'y'].to_numpy()
 R=np.column_stack([np.log1p(c.prey_records),c.prey_richness,order.to_numpy()])
 climate=c[fcols].to_numpy()
 for block in c.block.unique():
  test=c.block.eq(block).to_numpy();train=~test
  if min(y[train].sum(),len(y[train])-y[train].sum())<5:continue
  z=StandardScaler().fit(climate[train]).transform(climate)
  for model,U in [('order',R),('exact_presence',np.column_stack([R,f])),('relative_reporting',np.column_stack([R,rel])),('both',np.column_stack([R,f,rel]))]:
   X=np.column_stack([z,z*z,U]);X=StandardScaler().fit(X[train]).transform(X)
   q=LogisticRegression(C=1,solver='lbfgs',max_iter=1500).fit(X[train],y[train]).predict_proba(X[test])[:,1]
   for cell,truth,prob in zip(c.index[test],y[test],q):preds.append([bat,cell,block,model,truth,prob])
rr=pd.DataFrame(rows);rr.to_csv(P/'trait_surface_collinearity.csv',index=False)
pr=pd.DataFrame(preds,columns=['bat','cell','block','model','y','p'])
pr['logloss']=-(pr.y*np.log(pr.p.clip(1e-9,1-1e-9))+(1-pr.y)*np.log((1-pr.p).clip(1e-9,1-1e-9)))
pr['brier']=(pr.y-pr.p)**2
sc=pr.groupby(['bat','model']).agg(logloss=('logloss','mean'),brier=('brier','mean')).reset_index()
sc['auc']=pr.groupby(['bat','model']).apply(lambda g:roc_auc_score(g.y,g.p),include_groups=False).values
sc.to_csv(P/'reporting_sensitivity_species_scores.csv',index=False)
means=sc.groupby('model')[['logloss','brier','auc']].mean()
means.to_csv(P/'reporting_sensitivity_scores.csv')
orig=p.query("panel=='exact' and model=='orders'").sort_values(['bat','cell']).p
repl=pr.query("model=='order'").sort_values(['bat','cell']).p
assert np.allclose(orig,repl)
coverage=A.mean(axis=0)
summ={'prey_cell_presence_fraction':float(A.to_numpy().mean()),'median_species_cell_coverage':float(coverage.median()),'prey_occupy_over_80pct_cells':int((coverage>=.8).sum()),'median_cell_prey_richness':float(A.sum(axis=1).median()),'max_cell_prey_richness':int(A.sum(axis=1).max()),'trait_mean_joint_median_spatial_correlation':float(rr.joint_mean_presence_cor.median()),'trait_score_median_correlation_with_candidate_richness':float(rr.presence_richness_cor.median()),'median_joint_mean_abs_difference':float(rr.joint_mean_absdiff.median()),'posthoc_relative_count_models':means.reset_index().to_dict('records')}
(P/'diagnostic.json').write_text(json.dumps(summ,indent=2));print(json.dumps(summ,indent=2))

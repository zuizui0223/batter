"""Post-result diagnostic: correlations among jointly positive observations only."""
from pathlib import Path
import numpy as np,pandas as pd,json
from scipy.stats import spearmanr
P=Path(__file__).parent
q=pd.read_csv(P/'proxy_cell_counts.csv.gz');m=pd.read_csv(P/'catch_cell_taxon.csv.gz')
R=q.pivot(index='cell',columns='taxonID',values='independent_records')
A=m.pivot(index='cell',columns='taxonID',values='catch_per_event_equal_site_year').reindex(index=R.index,columns=R.columns).fillna(0)
good=R.sum(axis=1).gt(0)&A.sum(axis=1).gt(0)
A=A.loc[good];R=R.loc[good]
AR=A.div(A.sum(axis=1),axis=0);RR=R.div(R.sum(axis=1),axis=0)
def sp(a,b):
 return float(spearmanr(a,b).statistic) if len(a)>=5 and np.std(a)>0 and np.std(b)>0 else np.nan
rows=[]
for cell in A.index:
 use=A.loc[cell].gt(0)&R.loc[cell].gt(0)
 rows.append({'unit':'cell','id':cell,'n_joint_positive':int(use.sum()),'spearman_count':sp(A.loc[cell,use],R.loc[cell,use]),'spearman_relative':sp(AR.loc[cell,use],RR.loc[cell,use])})
for k in A.columns:
 use=A[k].gt(0)&R[k].gt(0)
 rows.append({'unit':'taxon','id':str(k),'n_joint_positive':int(use.sum()),'spearman_count':sp(A.loc[use,k],R.loc[use,k]),'spearman_relative':sp(AR.loc[use,k],RR.loc[use,k])})
z=pd.DataFrame(rows);z.to_csv(P/'positive_support_scores.csv',index=False)
s=z.groupby('unit').agg(n=('spearman_count','count'),n_relative=('spearman_relative','count'),median_support=('n_joint_positive','median'),median_spearman_count=('spearman_count','median'),median_spearman_relative=('spearman_relative','median')).reset_index()
s.to_csv(P/'positive_support_summary.csv',index=False);print(s.to_string(index=False))

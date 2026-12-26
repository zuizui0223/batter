from pathlib import Path
import pandas as pd,numpy as np
O=Path(__file__).resolve().parent;R=O.parents[1]
d=pd.read_csv(O/'paired_source_rows.csv')
v=['digit3_mm','digit5_mm','forearm_mm']
d[v]=np.log(d[v])
s=d.groupby(['accepted_key','source'])[v].mean().reset_index()
s['ratio']=s.digit3_mm-s.digit5_mm;s['D3_FA']=s.digit3_mm-s.forearm_mm;s['D5_FA']=s.digit5_mm-s.forearm_mm
q=s.groupby('accepted_key').filter(lambda g:len(g)>1)
q.groupby('accepted_key')[['ratio','D3_FA','D5_FA']].std().assign(sources=q.groupby('accepted_key').size()).to_csv(O/'source_agreement.csv')
t=pd.read_csv(O/'traits_direct.csv')
k=pd.read_csv(R/'database/tables/traits.csv.gz')[['accepted_key','digit3_over_digit5']]
t=t.merge(k,on='accepted_key').dropna(subset=['digit3_over_digit5'])
t['prior_log_ratio']=np.log(t.digit3_over_digit5)
t[['accepted_key','ratio','prior_log_ratio','sources','family']].to_csv(O/'prior_ratio_comparison.csv',index=False)
print('multi-source n',q.accepted_key.nunique(),q.groupby('accepted_key')[['ratio','D3_FA','D5_FA']].std().median().to_dict())
print('prior ratio correlation',len(t),t[['ratio','prior_log_ratio']].corr(method='spearman').iloc[0,1])

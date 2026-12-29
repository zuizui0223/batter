from pathlib import Path
import pandas as pd,numpy as np
P=Path(__file__).parent
s=pd.read_csv(P/'swiss_plot_year.csv')
assert len(s)==264 and s[['plot','year']].drop_duplicates().shape[0]==66 and s['plot'].nunique()==33
assert s.y.notna().sum()==242 and not s.duplicated(['plot','year','group']).any()
assert int(s.upper_active.sum()+s.lower_active.sum())==8989
assert int(s[s.group=='Ppipi'][['upper_bins','lower_bins']].to_numpy().sum())==55248
q=pd.read_csv(P/'swiss_predictions.csv.gz')
assert not q.duplicated(['split','ridge','group','plot','year','model']).any()
assert q.p.between(0,1).all() and q.y.between(0,1).all()
assert q.groupby(['split','ridge','group','model']).size().groupby(level=[0,1,2]).nunique().eq(1).all()
for split in ('plot','year'):
 r=q[(q.split==split)&(q.ridge==.5)].groupby(['group','model']).loss.mean().unstack()
 assert (r.loc[['LRE','SRE'],'matched_prey']<r.loc[['LRE','SRE'],'structure']).all()
 assert (r.loc[['MRE','Ppipi'],'matched_prey']>r.loc[['MRE','Ppipi'],'structure']).all()
i=pd.read_csv(P/'italy_predictions.csv.gz')
assert i.p.between(0,1).all() and not i.duplicated(['cohort','ridge','plot','bat','model']).any()
support=i[(i.ridge==.5)&(i.model=='direct_structure_total')].groupby('cohort').agg(bats=('bat','nunique'),rows=('bat','size'),passes=('passes','sum'))
assert tuple(support.loc['full'])==(9,52,713)
assert tuple(support.loc['peak_only'])==(10,60,732)
assert tuple(support.loc['stable'])==(4,44,697)
assert support.loc['peak_same_support'].equals(support.loc['full'])
assert support.loc['stable_peak'].equals(support.loc['stable'])
c=pd.read_csv(P/'source_audit.csv')
assert len(c)==10 and c.decision.str.startswith('ADMIT').sum()==2
print('PASS: source audit, paired unit counts, no prediction duplicate keys, common-support diagnostics, score direction')

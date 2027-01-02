import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from itertools import combinations
raw=pd.read_csv('current.csv')
db=pd.read_csv('db_traits.csv.gz').set_index('accepted_key')
b=raw.drop_duplicates('bat').set_index('bat').sort_index().join(db)
ids=b.index
rel=pd.read_csv('relatedness.csv.gz')
alias=dict(pd.read_csv('full_tree_aliases.csv').values[:,::-1])
tips=pd.Index(sorted(set(rel.species_a)|set(rel.species_b)))
ix=tips.get_indexer([x if x in tips else alias[x] for x in ids])
assert min(ix)>=0 and len(set(ix))==93
K=np.eye(len(tips))
i,j=tips.get_indexer(rel.species_a),tips.get_indexer(rel.species_b)
K[i,j]=K[j,i]=rel.shared_history
K=K[np.ix_(ix,ix)]
z=b[['ratio','lower_call','long_call','mass']];z=(z-z.mean())/z.std()
wing=cdist(z[['ratio']],z[['ratio']])
sound=cdist(z[['lower_call','long_call']],z[['lower_call','long_call']])/np.sqrt(2)
mass=cdist(z[['mass']],z[['mass']])
b['otherplant']=(b.diet_plant_pct-b.diet_fruit_pct-b.diet_nectar_pct).clip(lower=0)
d=b[['diet_invertebrate_pct','diet_vertebrate_pct','diet_fruit_pct','diet_nectar_pct','otherplant']]
d=d.div(d.sum(axis=1),axis=0)
diet=1-cdist(d,d,'cityblock')/2
g=b.foraging_group.fillna('unclassified').values

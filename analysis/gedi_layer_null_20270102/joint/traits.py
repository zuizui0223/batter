import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from itertools import combinations
raw=pd.read_csv('../../paired_vertical_20270101/current.csv')
db=pd.read_csv('../inputs/traits.csv').set_index('accepted_key')
b=raw.drop_duplicates('bat').set_index('bat').sort_index().join(db)
ids=b.index
K=pd.read_csv("../inputs/shared.csv",index_col=0).loc[ids,ids].values
z=b[['ratio','lower_call','long_call','mass']];z=(z-z.mean())/z.std()
wing=cdist(z[['ratio']],z[['ratio']])
sound=cdist(z[['lower_call','long_call']],z[['lower_call','long_call']])/np.sqrt(2)
mass=cdist(z[['mass']],z[['mass']])
b['otherplant']=(b.diet_plant_pct-b.diet_fruit_pct-b.diet_nectar_pct).clip(lower=0)
d=b[['diet_invertebrate_pct','diet_vertebrate_pct','diet_fruit_pct','diet_nectar_pct','otherplant']]
d=d.div(d.sum(axis=1),axis=0)
diet=1-cdist(d,d,'cityblock')/2
g=b.foraging_group.fillna('unclassified').values

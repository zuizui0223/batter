"""Recreate summaries from the extracted BatVertical_resources_v1 bundle."""
import pandas as pd,numpy as np,sys
from pathlib import Path
base=Path(sys.argv[1])
genera='Ficus Cecropia Piper Solanum Vismia'.split()
t=pd.read_csv(base/'links.csv').query("study!='L' and upper==upper")
diet=t.pivot_table(index=['sp','study'],columns='plant_genus',values='records',aggfunc='sum',fill_value=0)[genera]
diet=diet.div(diet.sum(1),axis=0).groupby('sp').mean()
diet.index.name='key'
diet.to_csv('food_weights.csv')
a=pd.read_csv(base/'wide_panels.csv')
a=a[a.forest.isin(pd.read_csv('sites.csv').forest)]
a=a[(a.forest!='Madre_Selva')|a.panel.str.contains('pooled')]
roster=a[['forest','key']].drop_duplicates().sort_values(['forest','key'])
roster.to_csv('food_inventory.csv',index=False)
b=pd.read_csv(base/'wide_panels.csv').drop_duplicates('key')[['key','ratio']]
b['D']=np.log(b.ratio)
b[['key','D']].dropna().to_csv('food_digits.csv',index=False)

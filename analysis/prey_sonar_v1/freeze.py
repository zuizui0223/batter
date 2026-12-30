import pandas as pd,pathlib
s=pd.read_csv('sites.csv')
z=pd.read_csv('candidates.csv').merge(s[['Plot_ID','cell']],on='Plot_ID').drop_duplicates(['DataSource_ID','cell'])
print(z.groupby('DataSource_ID').size())
z[['Plot_ID']].sort_values('Plot_ID').to_csv('snapshot.csv',index=False)

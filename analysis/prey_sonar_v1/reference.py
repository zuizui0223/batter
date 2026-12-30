from inputs import D,S
import pandas as pd
z=pd.read_csv('sites.csv')
a=z.groupby('DataSource_ID').agg(plots=('Plot_ID','size'),cells=('cell','nunique'),pre_filter_records=('records','sum')).reset_index()
a.merge(D).to_csv('sources.csv',index=False)

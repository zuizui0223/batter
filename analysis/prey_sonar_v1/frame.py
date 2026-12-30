from inputs import *
x=I[(I.Stratum=='Air') & I.Number.notna()].merge(P[['Plot_ID','Latitude','Longitude']],on='Plot_ID',validate='m:1')
ids=[1409,1495,1006,1520,1525,1526,1519,1465,502,1312,1340,1517,1493,1496,1524,1384,1310,465,249,1328,1403,1464,1470,1472,1527,1414,1471,300]
x=x[x.DataSource_ID.isin(ids)].copy()
z=x[['DataSource_ID','Plot_ID','Latitude','Longitude']].drop_duplicates().rename(columns=dict(Latitude='lat',Longitude='lon'))
z['rank']=z.DataSource_ID.map(dict(zip(ids,range(len(ids)))))
z=z.sort_values('rank').drop_duplicates(['lat','lon']);z['forest']='p'+z.Plot_ID.astype(str)
z=z[z.lat.abs()<51.6]
z['k']=z.groupby('DataSource_ID').cumcount()
z.sort_values(['k','rank']).to_csv('candidates.csv',index=False)
print(z.groupby('DataSource_ID').size(),flush=True)

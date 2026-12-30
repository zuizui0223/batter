import xml.etree.ElementTree as E,pandas as pd
u=pd.read_csv('../forest_wing_segments_v2/community.csv').drop_duplicates('bat').set_index('bat')
data=[]
for j,tab in enumerate(E.parse('mo').iter('table-wrap')):
 key=''
 for row in tab.iter('tr'):
  a=[''.join(i.itertext()).strip() for i in row.findall('td')]
  if len(a)==1:key=a[0].lower().replace(' ','_')
  elif len(a)>4 and key in u.index and pd.isna(u.loc[key,'call_bandwidth_khz']):
   data.append([key,'Jung2014_T'+str(j+1),a[0],int(a[-1].split('/')[0]),None,float(a[2].split('±')[0]),float(a[1].split('/')[2].split('±')[0])])
z=pd.read_csv('measurements.csv')
v=pd.DataFrame(data,columns=z.columns)
print(v.to_string(index=False));pd.concat([z[~z.source.str.contains('Jung')],v]).to_csv('measurements.csv',index=False)

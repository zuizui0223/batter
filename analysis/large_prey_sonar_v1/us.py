import numpy as np,pandas as pd
a=pd.read_csv('tr1_0_siteXspeciesMatrix.csv')
b=pd.read_csv('tr1_0_traits.csv')
h=pd.read_csv('survey.csv');h['Site']=h.location.str.title()
e=h.groupby('Site').eventDate.nunique()
a=a.merge(b[['validName','minWingspan','maxWingspan']],on='validName',how='left',validate='m:1')
a['span']=a[['minWingspan','maxWingspan']].mean(axis=1)
a['sized']=a.abundance*a.span.notna()
a['large']=a.abundance*(a.span>=40)
w=a.groupby('Site').agg(total=('abundance','sum'),sized=('sized','sum'),large=('large','sum'),dev=('Dev_1','first')).join(e.rename('events'))
w['large_per_event']=w.large/w.events
w.to_csv('us.csv')
print(w,w.sum())

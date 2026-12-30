from spatial import *
from cover import local
import pyreadr
d=pyreadr.read_r('bugg2_dat.rds')[None].merge(pyreadr.read_r('predict.rds')[None],on='SAMPLE_CODE',validate='1:1')
d['days']=(pd.to_datetime(d.COLL_DATE)-pd.to_datetime(d.START_DATE)).dt.days
d['month']=pd.to_datetime(d.COLL_DATE).dt.month
d=d.query('days>=2 & days<=21 & BIOMASS_PostMean>0').copy()
d['summer']=np.where(d.SITE_LATITUDE>0,d.month.isin([6,7,8]),d.month.isin([12,1,2]))
print(len(d),d.days.sum(),d.SITE.nunique(),d.COLL_DATE.min(),d.COLL_DATE.max(),flush=True)
z=d.groupby('SITE').agg(lat=('SITE_LATITUDE','median'),lon=('SITE_LONGITUDE','median'),n=('days','size'),days=('days','sum'),mass=('BIOMASS_PostMean','sum'),months=('month','nunique'),kind=('SITE_TYPE','first'))
z['daily']=z.mass/z.days
a=d[d.summer].groupby('SITE')[['BIOMASS_PostMean','days']].sum()
z['summer']=a.BIOMASS_PostMean/a.days
ix,iy=grid(z.lon.values,z.lat.values);z['cell']=[dict(zip(k,range(len(k)))).get(l,np.nan) for l in iy*360+ix]
c=pd.read_csv('../prey_sonar_v1/cells.csv.gz')
s=pd.read_csv('../prey_sonar_v1/species.csv',index_col=0).loc[r['keys']]
for name,sel in [('insect',(s.diet_invertebrate_pct>=90)&s.diet_primary),('direct',(s.diet_invertebrate_pct>=90)&s.diet_primary&(s.direct==1)),('aerial',s.foraging_group=='aerial')]:
 m=r['mask'][sel.values].astype(float);n=m.sum(0);c['n'+name]=n
 c[name]=m.T@s.voice_low.values[sel]/np.where(n>=3,n,np.nan)
z=z.join(c[['id','stems','low','high','g0_100','insect','direct','aerial','ninsect']],on='cell')
z['cover3']=[local(a,b) for a,b in zip(z.lat,z.lon)]
z.to_csv('life.csv')
print(z[['daily','n','months','insect','cover3','stems']].describe(),z.cell.nunique())

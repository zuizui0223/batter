from inputs import D,P,I
from spatial import *
import rasterio,glob
from pathlib import Path
from scipy.stats import rankdata
# Methods with several plots. Compare each series only with itself.
groups={1409:'mass',1495:'mass',1006:'moth',1312:'moth',1340:'moth',1465:'moth',1519:'mosquito',1520:'mosquito',1525:'mosquito',1526:'mosquito',1517:'mosquito',502:'aphid'}
x=I[(I.Stratum=='Air')&I.DataSource_ID.isin(groups)&I.Number.notna()].copy()
assert (x.Number>=0).all()
key=['DataSource_ID','Plot_ID']
x['v']=np.log1p(x.Number)
# mean within period then equal weight per period, within study and year remove common season
a=x.groupby(key+['Year','Period']).v.mean().reset_index()
b=a.groupby(['DataSource_ID','Year','Period']).v
a=a[b.transform('size')>=2].copy()
a['diff']=a.v-a.groupby(['DataSource_ID','Year','Period']).v.transform('mean')
z=a.groupby(key+['Year'])['diff'].mean().groupby(level=[0,1]).agg(['mean','size']).reset_index().merge(P[key+['Latitude','Longitude']],on=key,validate='1:1')
z['group']=z.DataSource_ID.map(groups)
z['sparse']=z.groupby('DataSource_ID')['mean'].transform(lambda u:-u.rank(pct=True))
z['sparse']-=z.groupby('DataSource_ID')['sparse'].transform('mean')
z['records']=x.groupby(key).size().reindex(pd.MultiIndex.from_frame(z[key])).values
ix,iy=grid(z.Longitude.values,z.Latitude.values)
z['cell']=pd.Series(iy*360+ix).map(dict(zip(k,range(len(k)))))
c=pd.read_csv('cells.csv.gz')
g=pd.read_csv('../wooded_sonar_v1/grid.csv.gz');assert np.array_equal(g.id,c.id)
c['tree']=g.tree/g.area
s=pd.read_csv('species.csv',index_col=0).loc[r['keys']]
for name,sel in [('insect',(s.diet_invertebrate_pct>=90)&s.diet_primary),('direct',(s.diet_invertebrate_pct>=90)&s.diet_primary&(s.direct==1)),('aerial',s.foraging_group=='aerial')]:
 m=r['mask'][sel.values].astype(float)
 n=m.sum(0);c['n'+name]=n
 c[name]=m.T@s.voice_low.values[sel]/np.where(n>=3,n,np.nan)
z=z.join(c[['id','stems','tree','low','high','g0_100','insect','direct','aerial','ninsect']],on='cell')
def local(lat,lon):
 vals=[]
 for x0 in np.unique(3*np.floor((lon+np.array([-.1,.1]))/3).astype(int)):
  for y0 in np.unique(3*np.floor((lat+np.array([-.05,.05]))/3).astype(int)):
   tile=('S' if y0<0 else 'N')+f'{abs(y0):02d}'+('W' if x0<0 else 'E')+f'{abs(x0):03d}'
   path='tiles/WorldCover_trees_30s_'+tile+'.tif'
   if not Path(path).exists():continue
   with rasterio.open(path) as f:
    x=x0+(np.arange(360)+.5)/120;y=y0+3-(np.arange(360)+.5)/120
    d=111.2*np.hypot((x-lon)*np.cos(np.radians(lat)),y[:,None]-lat)
    vals.extend(f.read(1)[d<=3])
 return np.nanmean(vals)
z['cover3']=[local(a,b) for a,b in zip(z.Latitude,z.Longitude)]
z.to_csv('sites.csv',index=False)
print('raw',len(x),'sites',len(z),'cells',z.cell.nunique(),flush=True)
print(z.groupby('group').agg({'Plot_ID':'size','records':'sum','cell':'nunique','insect':'count','stems':'count','cover3':'count'}))

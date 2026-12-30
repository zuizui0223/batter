import pyogrio,shapely,pyproj,numpy as np,pandas as pd
r=np.load('ranges.npz')
meta,_,geom,attr=pyogrio.raw.read('Ecoregions2017.shp',columns=['ECO_ID','ECO_NAME','BIOME_NUM','BIOME_NAME','REALM','LICENSE'])
d=pd.DataFrame(dict(zip(meta['fields'],attr)));print(d.nunique(),d.LICENSE.unique()[:1],flush=True)
print(d.groupby('BIOME_NUM').size(),flush=True)
x,y=pyproj.Transformer.from_crs(4326,6933,always_xy=True).transform(r['lon'],r['lat'])
a,b=np.meshgrid(np.arange(-2,3)/5,np.arange(-2,3)/5)
lon,lat=pyproj.Transformer.from_crs(6933,4326,always_xy=True).transform((x[:,None]+96486.27222222*a.ravel()).ravel(),(y[:,None]+96514.95774648*b.ravel()).ravel())
points=shapely.points(lon,lat)
tree=shapely.STRtree(points)
ids=np.full(len(points),-1,np.int32)
for j,g in enumerate(geom):
 poly=shapely.from_wkb(g);p=tree.query(poly,predicate='contains')
 ids[p]=j
print('land',sum(ids>=0),'unique',len(np.unique(ids)),flush=True)
np.savez_compressed('points.npz',ids=ids.reshape(len(x),25))
d.to_csv('legend.csv',index=False)

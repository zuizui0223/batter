import urllib.request,urllib.parse,concurrent.futures as cf,json,os,time
import pandas as pd,numpy as np
base='https://api.gbif.org/v1/'
genera='Ficus Cecropia Piper Solanum Vismia'.split()
os.makedirs('gb',exist_ok=True)
def get(path,query,out):
 fn='gb/'+out+'.json'
 if os.path.exists(fn):return json.load(open(fn))
 for i in range(3):
  try:
   r=urllib.request.urlopen(base+path+'?'+urllib.parse.urlencode(query,doseq=True),timeout=30)
   v=json.load(r)
   json.dump(v,open(fn,'w'));return v
  except Exception as ex:print(out,str(ex)[:140],flush=True);time.sleep(1)
 raise ValueError(out)
def match(g):
 v=get('species/match',dict(name=g,rank='GENUS',kingdom='Plantae'),g)
 print(g,v,flush=True)
 assert v['genus']==g and v['kingdom']=='Plantae' and v['rank']=='GENUS'
 return v['usageKey']
with cf.ThreadPoolExecutor(5) as pool:keys=list(pool.map(match,genera))
sites=pd.read_csv('sites.csv')
def query(arg):
 s,km=arg;x=s.lon;y=s.lat
 dx=km/111.2/np.cos(np.deg2rad(y));dy=km/111.2
 q=dict(taxonKey=keys,decimalLatitude='%.5f,%.5f'%(y-dy,y+dy),decimalLongitude='%.5f,%.5f'%(x-dx,x+dx),hasGeospatialIssue='false',limit=0,facet='genusKey',facetLimit=10)
 v=get('occurrence/search',q,s.forest+'_'+str(km))
 a={int(k['name']):k['count'] for k in v['facets'][0]['counts']}
 print(s.forest,km,v['count'],a,flush=True)
 return [s.forest,km,v['count']]+[a.get(k,0) for k in keys]
with cf.ThreadPoolExecutor(6) as pool:
 rows=list(pool.map(query,[(s,k) for k in [10,25,5] for s in sites.itertuples()]))
pd.DataFrame(rows,columns=['f','halfwidth_km','n']+genera).to_csv('food_gbif.csv',index=False)

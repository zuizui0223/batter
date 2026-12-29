from pathlib import Path
import pandas as pd,json,hashlib,urllib.request as u,urllib.parse as up,concurrent.futures as cf,time
P=Path(__file__).resolve().parent
A=P.parents[2]/'artifacts/accessible_prey_v1/raw';A.mkdir(parents=True,exist_ok=True)
def get(url,out):
 p=A/out
 if p.exists():return json.loads(p.read_bytes())
 for k in range(2):
  try:
   b=u.urlopen(u.Request(url,headers={'User-Agent':'bat-ecology-research/1.0'}),timeout=18).read();q=json.loads(b);p.write_bytes(b);return q
  except Exception as e:
   if k:raise
   time.sleep(1.5)
base='https://api.gbif.org/v1/'
t=get(base+'species/match?'+up.urlencode({'name':'Chiroptera','rank':'ORDER'}),'gbif_order.json')
assert t['canonicalName']=='Chiroptera' and t['matchType']=='EXACT'
cells=pd.read_csv(P.parent/'trait_interaction_resource_v1/catch_cells.csv').query('eligible==True').cell.tolist()
def fetch(cell):
 x,y=map(int,cell.split('_'))
 q={'taxonKey':t['usageKey'],'year':'2010,2019','hasCoordinate':'true','hasGeospatialIssue':'false','coordinateUncertaintyInMeters':'0,10000','decimalLongitude':f'{x},{x+.999999}','decimalLatitude':f'{y},{y+.999999}','limit':0,'facet':'speciesKey','facetLimit':300}
 url=base+'occurrence/search?'+up.urlencode(q)
 name='gbif_cell_'+cell+'.json';j=get(url,name)
 counts=j['facets'][0]['counts'];assert len(counts)<300 and sum(int(k['count']) for k in counts)<=j['count']
 return cell,j['count'],counts,url,hashlib.sha256((A/name).read_bytes()).hexdigest()
res=[];fail=[]
with cf.ThreadPoolExecutor(max_workers=5) as pool:
 jobs={pool.submit(fetch,c):c for c in cells}
 for j in cf.as_completed(jobs):
  try:
   r=j.result();res.append(r);print(r[0],r[1],len(r[2]),flush=True)
  except Exception as e:fail.append((jobs[j],str(e)));print('failed',jobs[j],e,flush=True)
keys=sorted({int(k['name']) for _,_,counts,_,_ in res for k in counts});print('keys',keys,flush=True)
def sp(k):
 q=get(base+'species/'+str(k),'gbif_species_'+str(k)+'.json')
 return k,q.get('canonicalName'),q.get('scientificName'),q.get('taxonomicStatus'),q.get('acceptedKey'),q.get('rank')
with cf.ThreadPoolExecutor(max_workers=5) as pool:
 spp=list(pool.map(sp,keys))
pd.DataFrame(spp,columns=['key','canonical','scientific','status','acceptedKey','rank']).to_csv(P/'gbif_species.csv',index=False)
pd.DataFrame([(c,n,int(k['name']),int(k['count'])) for c,n,cc,_,_ in res for k in cc],columns=['cell','allbat','key','records']).to_csv(P/'gbif_bat_counts.csv',index=False)
pd.DataFrame([(c,n,len(cc),sum(k['count'] for k in cc),url,sha) for c,n,cc,url,sha in res],columns=['cell','allbat','facet_species','faceted_records','url','sha256']).to_csv(P/'gbif_receipts.csv',index=False)
pd.DataFrame(fail,columns=['cell','error']).to_csv(P/'gbif_failures.csv',index=False)

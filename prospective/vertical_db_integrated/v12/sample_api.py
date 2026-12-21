import concurrent.futures,urllib.request,urllib.parse,json,pathlib,csv,zipfile,time
out=pathlib.Path('bulk_v12/raw');out.mkdir(exist_ok=True)
countries=['ID','MY','PH','TH','VN','CN','IN','JP','ZA','KE','CM','GH','NG','UG','TZ','MG']
fields='gbifID datasetKey occurrenceID species speciesKey scientificName taxonRank family genus countryCode decimalLatitude decimalLongitude coordinateUncertaintyInMeters eventDate year month day basisOfRecord occurrenceStatus individualCount license issue'.split()
def fetch(c):
 p=dict(taxonKey=734,country=c,hasCoordinate='true',hasGeospatialIssue='false',occurrenceStatus='PRESENT',limit=300)
 for i in range(3):
  try:
   with urllib.request.urlopen('https://api.gbif.org/v1/occurrence/search?'+urllib.parse.urlencode(p),timeout=60) as r:j=json.load(r)
   rows=[]
   for x in j['results']:
    x['gbifID']=x['key'];x['issue']=';'.join(x.get('issues',[]));rows.append({k:x.get(k) for k in fields})
   return c,j['count'],rows
  except Exception as e:
   if i==2: return c,None,[]
   time.sleep(2**i)
with concurrent.futures.ThreadPoolExecutor(5) as ex: res=list(ex.map(fetch,countries))
import io
s=io.StringIO();w=csv.DictWriter(s,fieldnames=fields,delimiter='\t');w.writeheader()
for c,n,rows in res:w.writerows(rows);print(c,n,len(rows),flush=True)
with zipfile.ZipFile(out/'occurrence.zip','w',zipfile.ZIP_DEFLATED) as z:z.writestr('sample.csv',s.getvalue())
(out/'receipt.json').write_text(json.dumps({'status':'API_SAMPLE','doi':None,'totalRecords':sum(len(x[2]) for x in res),'countries':{c:{'query_count':n,'rows':len(r)} for c,n,r in res}},indent=2))

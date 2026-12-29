from pathlib import Path
import pandas as pd,numpy as np,zipfile,hashlib,urllib.request,json
P=Path(__file__).parent;ROOT=P.parents[1];RAW=ROOT.parent/'artifacts/interaction_v1'
RAW.mkdir(parents=True,exist_ok=True)
zpath=RAW/'logghe_dwca.zip';url='https://ipt.biodiversity.be/archive.do?r=arthropod-trait-dataset'
if not zpath.exists():urllib.request.urlretrieve(url,zpath)
sha=hashlib.file_digest(open(zpath,'rb'),'sha256').hexdigest()
assert sha=='ffc505f8f642925a3323ce28228178d36a1e9d4aab24b55298d674a1d9f8873d'
with zipfile.ZipFile(zpath) as z:
 t=pd.read_csv(z.open('taxon.txt'),sep='\t',dtype={'id':str})
 m=pd.read_csv(z.open('measurementorfacts.txt'),sep='\t',dtype={'id':str})
 h=pd.read_csv(z.open('description.txt'),sep='\t',dtype={'id':str})
assert len(t)==4874 and t.id.is_unique and t.taxonRank.eq('species').all()
t['prey']=t.scientificName.str.extract(r'^([A-Z][a-z-]+ [a-z][a-z-]+)')[0].str.lower()
assert t.prey.is_unique and t.prey.notna().all()
m=m[m.measurementType.isin(['Body_size','Dispersal_ability'])].copy();m.measurementValue=pd.to_numeric(m.measurementValue,errors='coerce')
assert not m.duplicated(['id','measurementType']).any()
h=h[h.type.eq('Habitat_forest')].copy();h['forest_raw']=pd.to_numeric(h.description)
x=t[['id','taxonID','prey','order','family']].merge(m.pivot(index='id',columns='measurementType',values='measurementValue'),left_on='id',right_index=True,validate='one_to_one').merge(h[['id','forest_raw']],on='id',how='left',validate='one_to_one')
x['size_center']=x.groupby('order').Body_size.transform(lambda q:(q.rank(method='average')-.5)/len(q))-.5
x['forest_center']=x.forest_raw-x.groupby('order').forest_raw.transform('mean')
x['dispersal_center']=x.Dispersal_ability-x.groupby('order').Dispersal_ability.transform('mean')
assert len(x)==4874 and x.taxonID.is_unique and x.Body_size.gt(0).all()
x[['taxonID','prey','order','family','size_center','forest_center','dispersal_center']].sort_values('taxonID').to_csv(P/'full_candidates.csv.gz',index=False,compression={'method':'gzip','mtime':0})
# Same digit definitions and taxonomy as previous analysis.
b=pd.read_csv(ROOT/'database/tables/traits.csv.gz').set_index('accepted_key').join(pd.read_csv(ROOT/'analysis/ct_segment_roles_v1/total_traits.csv').query("dataset=='union_total'").set_index('key')[['t3','t5']]).join(pd.read_csv(ROOT/'database/tables/species.csv.gz').set_index('accepted_key')[['family','genus']])
for v in ['mass_g','peak_frequency_khz','call_bandwidth_khz']:b[v]=np.log(b[v].where(b[v]>0))
b[['family','genus','mass_g','t3','t5','peak_frequency_khz','call_bandwidth_khz']].to_csv(P/'bat_features.csv.gz',compression={'method':'gzip','mtime':0})
(P/'trait_source_receipt.json').write_text(json.dumps({'url':url,'doi':'10.15468/75g5z9','license':'CC BY-NC 4.0','sha256':sha,'bytes':zpath.stat().st_size,'species':len(x)},indent=2))
print('prepared',len(x),'candidate taxa and',len(b),'bat trait rows')

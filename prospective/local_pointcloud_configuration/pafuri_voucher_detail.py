"""Retrieve raw and interpreted public records for the fixed five candidates."""
from pathlib import Path
import hashlib,json,requests
OUT=Path('pafuri_detail_output');OUT.mkdir(exist_ok=True)
IDS={'1300191401':'38284','1300191390':'38285','1300191359':'38286','1300191408':'38287','1300191371':'38288'}
R={'records':[],'limits':['Exact five public candidate records only. No inferred adult status, species identification or experimental linkage.']}
fields=['catalogNumber','fieldNumber','scientificName','acceptedScientificName','species','taxonomicStatus','basisOfRecord','eventDate','locality','lifeStage','sex','preparations','recordedBy','identifiedBy','identificationRemarks','occurrenceRemarks','associatedReferences','associatedMedia','dynamicProperties','measurementType','measurementValue','measurementUnit']
def get(u):
    q=requests.get(u,timeout=(12,30),headers={'User-Agent':'Academic public voucher record audit'})
    b=q.content
    assert len(b)<=3_000_000
    s={'url':u,'http':q.status_code,'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b)}
    if q.status_code!=200:return s,None
    return s,q.json()
for gid,cat in IDS.items():
    rec={'gbifKey':gid,'catalogNumber_expected':cat}
    for kind,suffix in [('interpreted',''),('verbatim','/verbatim')]:
        try:
            m,j=get('https://api.gbif.org/v1/occurrence/'+gid+suffix)
            rec[kind]=m
            if j is None:continue
            if kind=='interpreted':
                assert str(j['catalogNumber'])==cat and str(j['eventDate']).startswith('1985-11-24')
            (OUT/(gid+'_'+kind+'.json')).write_text(json.dumps(j,indent=2,ensure_ascii=False)+'\n')
            d={}
            for k,v in j.items():
                name=k.rsplit('/',1)[-1].rsplit('#',1)[-1].rsplit(':',1)[-1]
                if name in fields and v not in (None,'',[]):d[name]=v
            rec[kind]['fields']=d
            rec[kind]['media_count']=len(j.get('media',[]))
            rec[kind]['facts']=j.get('facts',[])
            rec[kind]['extensions']=list(j.get('extensions',{}))
            rec[kind]['possible_measurement_keys']=[k for k,v in j.items() if any(x in k.lower() for x in ['measurement','digit','phalan','metacarp','forearm']) and v not in (None,'',[])]
        except Exception as e:rec.setdefault(kind,{})['error']=str(e)[:250]
    R['records'].append(rec)
R['status']='FINISHED'
(OUT/'receipt.json').write_text(json.dumps(R,indent=2,ensure_ascii=False)+'\n')
print('VOUCHER_DETAIL '+json.dumps(R,ensure_ascii=False),flush=True)

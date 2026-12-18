import requests,io,hashlib,openpyxl
url='https://bolin.su.se/data/uploads/wood-2022-bats-1.xlsx'
blob=b''
for start in range(0,210602,32768):
    end=min(start+32767,210601)
    r=requests.get(url,headers={'Range':f'bytes={start}-{end}','Accept-Encoding':'identity'},timeout=45,stream=True)
    print(start,r.status_code,r.headers.get('Content-Range'),r.headers.get('Content-Length'))
    r.raise_for_status()
    if r.status_code==200:
        blob=r.content
        break
    assert r.headers['Content-Range']==f'bytes {start}-{end}/210602'
    blob+=r.content
assert len(blob)==210602
print('SHA',hashlib.sha256(blob).hexdigest())
assert hashlib.sha256(blob).hexdigest()=='38ff90a6b607957794377f9cca8989a2e5e14e8a913188f6b36128eb4128fc9e'
from collections import defaultdict
from statistics import mean,stdev
from pathlib import Path
book=openpyxl.load_workbook(io.BytesIO(blob),data_only=True)
names={'eptnil':'eptesicus_nilssonii','pippyg':'pipistrellus_pygmaeus'}
data=defaultdict(list)
seen=set()
for id_,year,lat,lon,sp,sex,fa,T,A,S in list(book['Wing'].values)[1:]:
    if sp not in names:continue
    assert id_ not in seen
    seen.add(id_)
    if None in (fa,T,A,S):print('incomplete',id_);continue
    d3=T*fa
    d5=(fa+d3)/A
    err=abs(2*(fa+d3)*d5/100-S)/S
    data[names[sp]].append((d3,d5,d3/d5,err))
lines=['key,n,d3,d5,ratio,mean_ratio,sd,max_relative_area_error']
for k,values in sorted(data.items()):
    a,b,c,e=zip(*values)
    lines.append(','.join(map(str,[k,len(a),mean(a),mean(b),mean(a)/mean(b),mean(c),stdev(c),max(e)])))
for row in lines:print('SUMMARY',row)
Path(__file__).with_name('wood.csv').write_text('\n'.join(lines)+'\n')

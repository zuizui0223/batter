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
for sheet in openpyxl.load_workbook(io.BytesIO(blob),data_only=True):
    print('TABLE',sheet.title,sheet.max_row)
    for row in list(sheet.values)[:12]:print(str(row)[:360])

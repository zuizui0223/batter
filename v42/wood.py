import requests,io,hashlib,openpyxl
url='https://bolin.su.se/data/uploads/wood-2022-bats-1.xlsx'
r=requests.get(url,timeout=60)
print(r.status_code,len(r.content),hashlib.sha256(r.content).hexdigest())
r.raise_for_status()
for sheet in openpyxl.load_workbook(io.BytesIO(r.content),data_only=True):
    print(sheet.title,sheet.max_row)
    for row in list(sheet.values)[:12]:print(str(row)[:360])

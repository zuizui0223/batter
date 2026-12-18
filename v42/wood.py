import requests,io,hashlib,openpyxl
url='https://bolin.su.se/data/uploads/wood-2022-bats-1.xlsx'
import subprocess
subprocess.run(['curl','--retry','4','--retry-all-errors','--max-time','45','-fsSL',url,'-o','/tmp/wood.xlsx'],check=True)
blob=open('/tmp/wood.xlsx','rb').read()
print('SHA',hashlib.sha256(blob).hexdigest())
for sheet in openpyxl.load_workbook(io.BytesIO(blob),data_only=True):
    print('TABLE',sheet.title,sheet.max_row)
    for row in list(sheet.values)[:12]:print(str(row)[:360])

from plastic import *
os.environ['REGION']='1'
v=panel(mode='strict')
species(v,'same_rows',perm=999)
for j in ['Thayatal','Bavarian','Aargau']:
 species(panel(omit=j,mode='strict'),j,mode='strict',perm=999)
for j in v.bat.unique():
 d=v[v.bat!=j]
 while True:
  n=len(d);d=repeated(d);d=d[d.groupby(['site','guild']).bat.transform('size')>=2]
  if len(d)==n:break
 species(d,'sp',mode='strict',omit=j)
r=pd.DataFrame(R,columns='label metric omit tree forests species rows df term beta lo hi p shuffle sd'.split()).query('term=="combo"')
r.to_csv('matched.csv',index=False)
print(r.head(4).round(4).to_string(index=False),r.query('label=="sp"').beta.agg(['min','max']))

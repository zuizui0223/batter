from plastic import *
os.environ['REGION']='1'
v=panel()
pairs(v,'main',perm=1999)
for j in ['strict','regular']:
 d=panel(mode=j)
 species(d,j,mode=j,perm=999)
for site in v.forest.unique():
 species(panel(omit=site,mode='strict'),'drop',mode='strict',omit=site)
for i in v.bat.unique():
 pairs(v[v.bat!=i],'sp',omit=i)
for name,prof,j,cut in [('n10','main','',10),('overlap','overlap','',0),('nonEU','main','nonEU',0),('bones','main','bones',0),('ten','ten','',0)]:
 d=panel(prof,mode=j,cut=cut)
 pairs(d,name,perm=499)
 if j=='nonEU':d=d[~d.forest.isin(['Thayatal','Aargau','Bavarian'])]
 while len(d):
  n=len(d);d=repeated(d);d=d[d.groupby(['site','guild']).bat.transform('size')>=2]
  if len(d)==n:break
 species(d,name,mode='strict',perm=499)
r=pd.DataFrame(R,columns='label metric omit tree forests species rows df term beta lo hi p shuffle sd'.split())
p=pd.DataFrame(P,columns='label metric omit endpoint term forests species pairs comparisons pair_mean raw_mean beta shuffle sd'.split())
r.to_csv('strict.csv',index=False);p.to_csv('regional.csv',index=False)
print(r.query('term=="combo" and label!="drop"').round(4).to_string(index=False));print(r.query('term=="combo" and label=="drop"').beta.agg(['min','max']))
print(p.query('term=="combo" and label!="sp"').pivot(index='label',columns='endpoint',values='shuffle'))
print(p.query('term=="combo" and label=="sp"').groupby('endpoint').beta.agg(['min','max']))

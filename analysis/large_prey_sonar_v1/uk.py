from spatial import *
from cover import local
import re,zipfile
from striprtf.striprtf import rtf_to_text
f=zipfile.ZipFile('sd')
def get(s):return f.open(next(p for p in f.namelist() if p.endswith(s)))
doc=rtf_to_text(get('.rtf').read().decode('latin1'))
def deg(s):
 a,b,c=map(float,re.findall(r'[\d.]+',s));return a+b/60+c/3600
sites=pd.DataFrame([[k,n,deg(a),-deg(b)] for k,n,a,b in re.findall(r'^(T\d+)\|([^|]+)\|([^,]+),([^|]+)\|',doc,re.M)],columns=['SITECODE','name','lat','lon'])
x=doc.split('Q8|Quality code (see below)')[-1].split('Explanatory Information: Quality codes')[0]
names=dict(re.findall(r'^(\d+)\|([A-Z][a-z]+ [a-z]+)\b',x,re.M))
t=pd.read_csv('tr0_0_FinalBiomassEstimates.csv',encoding='latin1')
old=pd.read_csv('tr0_0_Species_macro.csv',encoding='latin1')
aliases=old[['RIS_BINOMIAL','SPECIES']].drop_duplicates().drop_duplicates('RIS_BINOMIAL',keep=False).set_index('RIS_BINOMIAL').SPECIES.to_dict()
names['313']='Xestia c-nigrum'
t=t.groupby('SPECIES')[['FOREWING_MED','PRED_DRY_MASS']].median()
def prep(df):df['date']=pd.to_datetime(df.SDATE,format='%d-%b-%y');return df
key=['SITECODE','LCODE','date']
a=prep(pd.read_csv('ecn.csv'));u=prep(pd.read_csv(get('IM2.csv')))
bad=a.FIELDNAME.str.startswith('Q')
u=u.merge(a[bad][key].drop_duplicates().assign(bad=1),on=key,how='left')
q=pd.read_csv(get('qtext.csv'),encoding='latin1')
for r0 in q.itertuples():
 if not any(w in r0.DESCRIPTION for w in ['intermittently','No sample','No moth','Bulb']):continue
 u.loc[(u.SITECODE==r0.SITECODE)&(u.LCODE==r0.LCODE)&u.date.between(*pd.to_datetime([r0.FROM_DATE,r0.TO_DATE],format='%d-%b-%y')),'bad']=1
u=u[u.bad.isna() & u.SPERIOD_D.between(1,7)].copy()
print("ambiguous",u.duplicated(key,keep=False).sum());u=u.drop_duplicates(key,keep=False)
assert not u.duplicated(key).any()
x=a[~bad].merge(u[key],on=key,validate='m:1');x['taxon']=x.FIELDNAME.map(names);x['match']=x.taxon.map(lambda s:s if s in t.index else aliases.get(s,s))
x=x.join(t[['FOREWING_MED','PRED_DRY_MASS']],on='match')
x['matched']=x.VALUE*x.FOREWING_MED.notna()
print(len(u),len(x),x.VALUE.sum(),x.matched.sum(),x.dropna(subset='FOREWING_MED').match.nunique(),x.VALUE.min(),x[x.FOREWING_MED.isna()].groupby('taxon').VALUE.sum().nlargest(6))
x.groupby(['FIELDNAME','taxon','match','FOREWING_MED','PRED_DRY_MASS'],dropna=False).VALUE.sum().to_csv('mapping.csv')
for n in [12,15,18,20,25]:
 x['n'+str(n)]=x.VALUE*(x.FOREWING_MED>=n)
 x['mg'+str(n)]=x['n'+str(n)]*x.PRED_DRY_MASS
x['mg']=x.matched*x.PRED_DRY_MASS
v=u.merge(x.groupby(key)[['VALUE','matched','mg']+list(x.filter(regex='^(mg|n)[0-9]+$'))].sum(),on=key,how='left').fillna(0)
v['month']=v.date.dt.month
y=v.groupby(['SITECODE','YEAR','month']).sum(numeric_only=True).reset_index().drop(columns=['LCODE','WEEK','bad'])
y.to_csv('moth_month.csv',index=False)
w=y[y.month.between(6,8)].groupby('SITECODE').sum(numeric_only=True).drop(columns=['YEAR','month'])
w=w.join(sites.set_index('SITECODE'))
w['cover3']=[local(a,b) for a,b in zip(w.lat,w.lon)]
ix,iy=grid(w.lon.values,w.lat.values);w['cell']=[dict(zip(k,range(len(k)))).get(l,np.nan) for l in iy*360+ix]
w.to_csv('uk.csv')
print(w[['name','SPERIOD_D','matched','n20','cover3','cell']])

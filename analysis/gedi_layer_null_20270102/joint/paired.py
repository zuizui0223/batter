from traits import *
from scipy.stats import t
D=pd.read_csv('matches.csv.gz')
E=['rh99_5km','pgap_5km','middle_5km','resource15']
G=dict(zip(ids,g))
P=D.drop_duplicates('pair').set_index('pair')[['a','b','wing','low','long','size','kin','food','same','fruit','method']].copy()
P['guild']=['+'.join(sorted([G[a],G[b]])) for a,b in zip(P.a,P.b)]
P['sound']=np.hypot(P.low,P.long)/np.sqrt(2)
P['capture']=1.*(P.method=='capture')
for k in ['wing','low','long','sound']:P['d'+k]=abs(P[k])
P['Mw']=P.dwing*P.same
P['Ms']=P.dsound*P.same
for k in E:D[k]=abs(D[k])
def collapse(h,n=0):
 x=h.groupby(['pair','f','side','u'])[['co','delta','raw']+E[:n]].mean()
 y=x.groupby(level=[0,1,2]).mean()
 y['num']=x.groupby(level=[0,1,2]).size()
 a=y.xs(1,level=2);b=y.xs(-1,level=2)
 r=(a+b).dropna()
 r.co/=2
 r['minN']=np.minimum(a.num,b.num)
 r['sitegap']=abs(r.co)-abs(r.co-r.delta)
 r['restrict']=r.minN>=2
 v=r.groupby(level=0).mean()
 v['n']=r.groupby(level=0).size()
 v=v[v.n>=2].join(P)
 v['gap']=abs(v.co)-abs(v.co-v.delta)
 v['uncorrected']=abs(v.co)-abs(v.co-v.raw)
 for k in ['wing','low','long']:v['dir'+k]=np.sign(v[k])*v.delta
 return v

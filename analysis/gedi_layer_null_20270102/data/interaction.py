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
controls=['size','kin','food','capture']
def estimate(v,n):
 res={}
 for lab,y,c,tests in [
 ('distance','gap',['dwing','dsound'],['dwing','dsound']),
 ('split','gap',['dwing','dlow','dlong'],['dwing','dlow','dlong']),
 ('raw','uncorrected',['dwing','dsound'],['dwing','dsound']),
 ('site','sitegap',['dwing','dsound'],['dwing','dsound']),
 ('guild','gap',['dwing','dsound','Mw','Ms'],['Mw','Ms'])]+[('direction','dir'+k,['dwing','dlow','dlong'],['d'+k]) for k in ['wing','low','long']]:
  if lab=='guild' and v.same.nunique()<2:continue
  a=v[[y]+c+controls+E[:n]].astype(float)
  a=(a-a.groupby(v.guild).transform('mean')).values
  X=a[:,1:]; Y=a[:,0]
  b=np.linalg.lstsq(X,Y,rcond=1e-9)[0]
  for key in tests:
   j=c.index(key)
   if np.linalg.matrix_rank(X)>np.linalg.matrix_rank(np.delete(X,j,axis=1)):res[lab+'_'+key]=b[j]
 return pd.Series(res)
R=[];L=[]
for name,h,n in [('full',D,0),('same',D[D.same],0),('different',D[~D.same],0),('fruit',D[D.fruit],0),('capture',D[D.method=='capture'],0),('anchors4',D[D.n>=4],0),('gedi',D,3),('fruit_env',D[D.fruit],4),('single',D[~D.f.isin(['Belarus','Redwood_CA'])&~D.u.isin(['Belarus','Redwood_CA'])],0)]:
 h=h.dropna(subset=E[:n]);v=collapse(h,n)
 if name=='full':
  assert np.allclose(v.delta,pd.read_csv('pairs.csv').set_index('pair').delta.reindex(v.index))
  v.to_csv('interaction_pairs.csv')
 if n:v.to_csv(name+'_pairs.csv')
 h=h[h.pair.isin(v.index)]
 fs=sorted(set(h.f)|set(h.u));sp=sorted(set(v.a)|set(v.b))
 b=estimate(v,n)
 F=pd.DataFrame([estimate(collapse(h[(h.f!=k)&(h.u!=k)],n),n) for k in fs],index=fs)
 S=pd.DataFrame([estimate(v[(v.a!=k)&(v.b!=k)],n) for k in sp],index=sp)
 for tp,j in [('forest',F),('species',S)]:L.append(j.assign(model=name,unit=tp))
 for k,val in b.items():
  ci=F[k].std(ddof=0,skipna=False)*np.sqrt(len(fs)-1)*t.ppf(.975,len(fs)-1)
  R.append([name,k,len(fs),len(sp),len(v),val,val-ci,val+ci,F[k].min(),F[k].max(),S[k].min(),S[k].max()])
o=pd.DataFrame(R,columns='model term groups species pairs beta lo hi fmin fmax smin smax'.split())
o.to_csv('interaction_results.csv',index=False)
pd.concat(L).to_csv('interaction_delete.csv')
print(o[(o.model=='full')|o.term.str.startswith('distance')|(o.lo*o.hi>0)].round(3).to_string(index=False))

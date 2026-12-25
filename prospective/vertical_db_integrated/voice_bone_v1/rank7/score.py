from rank7 import *
one=pd.read_csv('single.csv.gz')
two=pd.read_csv('double.csv.gz').merge(d[['f','p','s','q','method','both','n']],on=['f','p','s'],validate='many_to_one')
def pair(h,cols):
 v=h.merge(h,on=cols,suffixes=('a','b'))
 v=v[v.sa<v.sb].copy()
 v['obs']=(v.qa-v.qb).round(11)
 v['est']=(v.preda-v.predb).round(11)
 assert ((v.est*(v.ranka-v.rankb))>=-1e-10).all()
 v['complete']=v.botha&v.bothb
 v['deep']=v.na.ge(10)&v.nb.ge(10)
 v['hit']=np.where(v.est==0,.5,(v.obs*v.est>0).astype(float))
 return v
ids=['model','held','method','f','p']
a=pair(one[ids+['s','q','pred','both','rank','n']],ids)
a=a[a.obs!=0]
rows=[]
for case,b in [('all',a),('complete',a[a.complete]),('GEDI',a[a.f.isin(forests)]),('GEDIcomplete',a[a.f.isin(forests)&a.complete])]:
 for (m,met),v in b.groupby(['model','method']):
  z=v.groupby(['f','p']).hit.mean().groupby('f').mean()
  dy=v.groupby(['sa','sb']).hit.mean()
  rows.append([case,m,met,len(z),len(dy),len(v),z.mean(),dy.mean()])
pd.DataFrame(rows,columns='scope model method forests dyads comparisons forest_accuracy dyad_accuracy'.split()).to_csv('orders.csv',index=False)
b=pair(two,ids)
c=b[b.held.str.split('|',regex=False).str[0]==b.f].merge(b[b.held.str.split('|',regex=False).str[1]==b.f],on=['model','held','method','sa','sb'],suffixes=('1','2'))
assert (c.est1*c.est2>=-1e-10).all()
c['stable']=c.obs1*c.obs2>0
c['delta']=abs(c.obs2)-abs(c.obs1)
c['forecast']=abs(c.est2)-abs(c.est1)
c['direction']=np.where(abs(c.forecast)<1e-9,.5,(c.forecast*c.delta>0)*1.)
c.loc[abs(c.delta)<1e-9,'direction']=np.nan
c['mae']=abs(c.delta-c.forecast);c['change']=abs(c.delta);c['size']=abs(c.forecast)
c['right']=(c.obs1*c.est1>0)&(c.obs2*c.est2>0)
c['joint']=c.direction*c.right
c['complete']=c.complete1&c.complete2
c['deep']=c.deep1&c.deep2
c['focal']=(c.sa=='artibeus_lituratus')&(c.sb=='carollia_perspicillata')
c['nontie']=c.obs1*c.obs2!=0
c['same']=c.stable*1.
c[c.model=='joint']['held method sa sb p1 p2 obs1 obs2 est1 est2 stable complete deep delta forecast direction mae right'.split()].to_csv('paired.csv',index=False)
out=[];edges=[]
for nm,v in [('stable',c[c.stable]),('both',c[c.stable&c.complete]),('other',c[c.stable&~c.focal]),('deep',c[c.stable&c.deep]),('focal',c[c.stable&c.focal]),('all',c[c.nontie]),('allBoth',c[c.nontie&c.complete])]:
 for (m,method),z in v.groupby(['model','method']):
  cols='direction mae change size right joint same'.split()
  w=z.groupby(['held','p1','p2'])[cols].mean().groupby('held').mean()
  dy=z.groupby(['sa','sb'])[cols].mean()
  out.append([nm,m,method,len(set(z.f1)|set(z.f2)),len(w),len(z),len(dy),*w.mean(),dy.direction.mean(),dy.mae.mean(),(w.mae<w.change-1e-9).sum()])
  edges.append(w.reset_index().assign(scope=nm,model=m,method=method))
pd.DataFrame(out,columns='scope model method forests edges records dyads direction mae change magnitude ranks joint stable dyad_dir dyad_mae wins'.split()).to_csv('gaps.csv',index=False)
pd.concat(edges).to_csv('edges.csv',index=False)
v=one[(one.model=='joint')&one.f.isin(forests)].copy()
H=pd.read_csv('horizontal.csv').rename(columns={'forest':'f','species':'s'})
H.s=H.s.replace({'hsunycteris_thomasi':'lonchophylla_thomasi'})
v=v.merge(H[['f','s','H']],how='left',validate='many_to_one')
for j in range(7):v['score'+str(j)]=v.H*v['layer'+str(j)]
assert np.allclose(v.filter(regex='^score').sum(1,min_count=7),v.H,equal_nan=True)
v.to_csv('cube.csv',index=False)
print(len(v),v.H.count())


import numpy as np,pandas as pd,sqlite3,base64,io,zipfile,hashlib,sys
from pathlib import Path
from scipy.linalg import null_space,cho_solve,cho_factor
from scipy.optimize import minimize,minimize_scalar
from scipy.stats import t
here=Path(__file__).resolve().parent
out=Path(sys.argv[1]) if len(sys.argv)>1 else here/'results'
out.mkdir(parents=True,exist_ok=True)
src=here.parents[1]/'prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
blob=base64.b64decode(src.read_bytes()) if src.exists() else (here/'frozen.zip').read_bytes()
assert hashlib.sha256(blob).hexdigest()=='41092c1894087935411b2d6e588acee608687cc80ae92c0ee10358c5f3938bd2'
z=zipfile.ZipFile(io.BytesIO(blob))
db=sqlite3.connect(':memory:');db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
x=pd.read_sql("select taxon_key,source_field,numeric_value,source_flag from trait_source_values where source='digits'",db)
a=pd.read_csv(z.open('pair_decisions_v09.csv')).query('count_total>=5 and effort_ratio>0').dropna(subset=['taxon_key'])
a=a.merge(x.pivot(index='taxon_key',columns='source_field',values='numeric_value')[['LD3','LD5','FL']].rename(columns=lambda k:'d'+k),on='taxon_key')
a=a.rename(columns={'landscape_id':'forest','panel_id':'panel','taxon_key':'sp'})
a['u']=a.upper_count/(a.upper_count+a.lower_count*a.effort_ratio)
a['S']=np.log(a.dLD3/a.dLD5)
a['clean']=~a.sp.isin(x[x.source_flag.eq('suspect')].taxon_key)
def eligible(a,minimum=5):
 g=a.groupby('panel')
 return a[(g.sp.transform('size')>=minimum)&(g.u.transform('nunique')>=3)&(g.S.transform('nunique')>=3)].copy()
a=eligible(a.dropna(subset=['S']))
from itertools import combinations,permutations,product
a=eligible(a.dropna(subset=['S']))
names=pd.read_csv(here/'mapped.csv').sp
b=eligible(a[a.sp.isin(names)])
def pairs(b):
 rows=[]
 for pan,h in b.groupby('panel'):
  for i,j in combinations(h.sort_values('S').itertuples(),2):
   assert i.effort_ratio==j.effort_ratio
   rows.append([i.forest,pan,i.method,i.sp,j.sp,i.genus==j.genus,i.clean and j.clean,j.S-i.S,i.u,j.u,j.u-i.u,min(i.count_total,j.count_total),i.genus,j.genus])
 q=pd.DataFrame(rows,columns='forest panel method low high same clean delta uL uH gap n gL gH'.split())
 q['score']=np.sign(q.gap)
 q['pair']=q.low+'|'+q.high
 q['pct']=100*np.expm1(q.delta)
 return q
q=pairs(b)
c=q[q.same].copy()
ref=pd.read_csv(here/'reference.csv')
assert sorted(zip(c.panel,c.pair,c.score))==sorted((i.panel,'|'.join(sorted([i.first,i.second],key=lambda sp:b[b.sp==sp].S.iloc[0])),i.concordance) for i in ref.itertuples())
c.to_csv(out/'comparisons.csv',index=False)
s=c.groupby('pair').agg(pct=('pct','first'),clean=('clean','first'),forests=('forest','nunique'),wins=('score',lambda x:sum(x>0)),loss=('score',lambda x:sum(x<0)),tie=('score',lambda x:sum(x==0)),gap=('gap','mean'))
s.to_csv(out/'pairs.csv')
print(s.round(3).to_string())
# Descriptive comparison within and across genera.
d=q[q.clean].copy()
d['band']=np.select([d.pct<=2,d.pct<=5],['0-2','2-5'],default='5+')
def summarize(v):
 r=v[v.score!=0]
 return dict(rows=len(v),distinct=v.pair.nunique(),forests=v.forest.nunique(),ties=len(v)-len(r),wins=sum(r.score>0),trials=len(r),rate=(r.score>0).mean(),pair_rate=r.groupby('pair').score.mean().add(1).mean()/2,median_delta=v.pct.median(),median_gap=100*v.gap.abs().median())
def split(d,label):
 groups=[('all',d),('near',d[d.pct<=5]),('far',d[d.pct>5])]
 return [dict(sample=label,group=k,**summarize(v)) for k,v in groups]
sc=[]
for name,v in [('same',d[d.same]),('different',d[~d.same]),('ten',d[d.same&(d.n>=10)]),('capture',d[d.same&(d.method=='capture')]),('unfiltered',c),('exclude_Al',c[~c.pair.str.contains('artibeus_lituratus')]),('flagged',c[~c.clean])]:
 sc.extend(split(v,name))
# Amalgamate by pair and landscape before comparing order in other forests.
rec=[]
for pair,g in c.groupby('pair'):
 for f,panel,method,score in zip(g.forest,g.panel,g.method,g.score):
  z=g[(g.forest!=f)&(g.method==method)].groupby('forest').gap.mean()
  if len(z) and score and z.mean()!=0:rec.append([pair,f,panel,score>0,np.sign(z.mean())==score,g.clean.iloc[0],g.pct.iloc[0]])
rc=pd.DataFrame(rec,columns='pair forest panel digit other clean pct'.split())
rc.to_csv(out/'recurrence.csv',index=False)
print(rc.groupby(['clean',rc.pct>5]).agg({'digit':['size','sum'],'other':'sum','pair':'nunique'}))
# External comparisons restricted to exact species pairs in the 54 original comparisons.
extra=[]
for forest in ['iwokrama','pakitza']:
 h=pd.read_csv(here/'source'/(forest+'.csv'))
 if forest=='iwokrama':r=h.set_index('sp').upper_pct46/100
 else:
  h=h[(h.review=='ok')&(h.N_printed>=5)&(h.N_printed==h.n_cells)]
  r=pd.Series((1-h.h0_5/h.N_printed).values,index=h.taxon_original.str.lower().str.replace(' ','_'))
 assert r.index.is_unique
 for name,t0 in s.iterrows():
  l,u=name.split('|')
  if l in r and u in r and np.isfinite(r[l]+r[u]):
   extra.append([forest,name,t0.clean,t0.pct,r[l],r[u],np.sign(r[u]-r[l])])
ext=pd.DataFrame(extra,columns='forest pair clean pct uL uH score'.split());ext.to_csv(out/'external.csv',index=False)
print(ext[ext.clean].round(3).to_string(index=False))
# Full overlap with v4 capture roster (different estimand from trained predictions).
v4=pd.read_csv(here/'source/capture.csv').query("use==True").merge(pd.read_csv(here/'source/digits.csv').query("source_flag=='ok'"),on='sp')
v4=v4[v4.sp.isin(names)].copy()
print('v4',len(v4),v4.sp.nunique())
v4['S']=np.log(v4.LD3/v4.LD5);v4['method']='capture';v4['u']=v4.U/(v4.U+v4.r*v4.L);v4['count_total']=v4.U+v4.L;v4['effort_ratio']=v4.r;v4['clean']=True
v=pairs(v4);sc.extend(split(v[v.same],'v4'))
sc=pd.DataFrame(sc);sc.to_csv(out/'scores.csv',index=False)
print(sc.round(3).to_string(index=False))
# Match within panel, focal species and direction, without seeing outcome or ties.
mat=[]
for i in d[d.same].itertuples():
 for who in ['low','high']:
  for rule in ['same_focal','panel_only']:
   if rule=='panel_only' and who=='high':continue
   v=d[(~d.same)&(d.panel==i.panel)]
   if rule=='same_focal':v=v[v[who]==getattr(i,who)]
   v=v.assign(err=(v.delta-i.delta).abs()).sort_values(['err','pair'])
   if v.empty:continue
   j=v.iloc[0]
   mat.append([rule,i.panel,i.pair,who,i.pct,i.score,j.pair,j.pct,j.score,j.err])
mat=pd.DataFrame(mat,columns='rule panel pair who pct score control cpct cscore err'.split())
mat.to_csv(out/'matches.csv',index=False)
results=[]
for (rule,near),v0 in mat.groupby(['rule',mat.pct<=5]):
 for caliper in [.005,.01,.02,1]:
  v=v0[v0.err<=caliper]
  t0=v.groupby(['panel','pair'])[['pct','score','cpct','cscore']].mean()
  results.append([rule,near,caliper,len(t0),v.pair.nunique(),t0.pct.mean(),t0.cpct.mean(),(1+t0.score.mean())/2,(1+t0.cscore.mean())/2])
res=pd.DataFrame(results,columns='rule near caliper rows pairs pct cpct same control'.split())
print(res.round(3).to_string(index=False));res.to_csv(out/'match_summary.csv',index=False)
# Exact permutation within each genus using common species labels across forests.
dd=d[d.same & (d.score!=0)]
values=b.drop_duplicates('sp').set_index('sp').S
per=[]
for genus,h in dd.groupby('gL'):
 spp=sorted(set(h.low)|set(h.high));v=values.loc[spp]
 gs=[]
 for perm in permutations(v):
  r=pd.Series(perm,index=spp)
  z=h.high.map(r)-h.low.map(r)
  w=(np.sign(z)==h.score);f=abs(z)>np.log(1.05)
  gs.append([sum(w),sum(w&f),sum(f),len(w),(np.sign(z)*h.score).groupby(h.pair).mean().sum(),(z*h.score).groupby(h.pair).mean().sum()])
 per.append(gs)
p=np.array(list(product(*per))).sum(axis=1)
win,wf,nf,n,ps,cont=p.T
def test(label,x):
 x0=x[0];xx=x[np.isfinite(x)]
 return [label,x0,len(xx),np.mean(xx>=x0-1e-12),np.mean(abs(xx)>=abs(x0)-1e-12)]
with np.errstate(invalid='ignore'):
 diff=wf/nf-(win-wf)/(n-nf)
 testrows=[test('signed_accuracy',2*win/n-1),test('pair_mean',ps/dd.pair.nunique()),test('signed_log_gap',cont/dd.pair.nunique()),test('far_near',diff)]
tst=pd.DataFrame(testrows,columns='statistic observed layouts upper_p abs_p'.split())
print(tst);tst.to_csv(out/'permutation.csv',index=False)
# Describe how often directions actually switch across distinct forests
rs=[]
for (pair,method),v in c[c.clean].groupby(['pair','method']):
 w=v.groupby('forest').gap.mean();w=w[w!=0]
 if len(w)>1:rs.append([pair,method,v.pct.iloc[0],len(w),sum(w>0),sum(w<0),min(w)<0<max(w)])
rev=pd.DataFrame(rs,columns='pair method pct forests wins losses switches'.split())
print(rev.to_string(index=False));rev.to_csv(out/'switches.csv',index=False)
# Exact conditional homogeneity test via exhaustive enumeration. Each table
# fixes panel margins, and joint conditioning eliminates the common odds ratio.
from scipy.special import gammaln,logsumexp
def logc(n,k):return gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)
def conv(a,b):
 q=np.full(len(a)+len(b)-1,-np.inf)
 for i,v in enumerate(a):q[i:i+len(b)]=np.logaddexp(q[i:i+len(b)],v+b)
 return q
def hetero(g):

 weights=[];obs=[];signs=[]
 for t in g.itertuples():
  low,high=b[b.panel==t.panel].set_index('sp').loc[[t.low,t.high]].itertuples()
  n1,n2=int(low.count_total),int(high.count_total)
  u=int(low.upper_count+high.upper_count)
  k=np.arange(max(0,u-n1),min(n2,u)+1)
  weights.append(logc(n2,k)+logc(n1,u-k))
  obs.append(int(high.upper_count)-k[0]);signs.append(np.sign(k*n1-(u-k)*n2))
 suffix=[np.array([0.])]
 for w in weights[::-1]:suffix.insert(0,conv(w,suffix[0]))
 def paths(i,left):
  if i==len(weights):
   if left==0:yield ()
   return
  for k in range(max(0,left-len(suffix[i+1])+1),min(left,len(weights[i])-1)+1):
   for tail in paths(i+1,left-k):yield (k,)+tail
 ks=np.asarray(list(paths(0,sum(obs))))
 stat=sum(w[ks[:,i]] for i,w in enumerate(weights))
 assert np.isclose(logsumexp(stat),suffix[0][sum(obs)])
 prob=np.exp(stat-logsumexp(stat))
 score=np.stack([w[ks[:,i]] for i,w in enumerate(signs)])
 actual=sum(w[j] for w,j in zip(weights,obs))
 return dict(p=prob[stat<=actual+1e-8].sum(),null_switch=prob[(score.max(0)>0)&(score.min(0)<0)].sum(),tables=len(g),forests=g.forest.nunique(),observed_switch=(g.score.min()<0<g.score.max()),support=len(stat))
ht=pd.DataFrame([dict(pair=k,**hetero(g)) for k,g in c[c.clean&(c.method=='capture')].groupby('pair') if g.forest.nunique()>1])
ht=ht.sort_values("p");ht["holm"]=np.minimum(1,np.maximum.accumulate(ht.p.values*np.arange(len(ht),0,-1)))
print(ht.round(5).to_string(index=False));ht.to_csv(out/'conditional.csv',index=False)
ph=c[c.pair.eq('phyllostomus_elongatus|phyllostomus_hastatus')]
loo=pd.DataFrame([dict(omit=f,**hetero(ph[ph.forest!=f])) for f in ph.forest])
print(loo);loo.to_csv(out/'phyllostomus.csv',index=False)
assert len(c)==54 and len(s)==18 and (c.score>0).sum()==27 and len(dd)==33
assert len(v4)==135 and len(per)==8 and len(p)==6912
# Descriptive standardisation. Replace different-genus mix by same-genus bin shares.
def rates(h):
 vv=h[h.score!=0];return (vv.score>0).mean(),(vv.pct<=5).mean()
ss=d[d.same];oo=d[~d.same]
st,mix=rates(ss);ot,_=rates(oo)
bins=[]
for cutoff in [1,2,5,8,10]:
 w=(ss[ss.score!=0].pct<=cutoff).mean()
 v=w*rates(oo[oo.pct<=cutoff])[0]+(1-w)*rates(oo[oo.pct>cutoff])[0]
 print('cut',cutoff,'within',st,'between',ot,'adjusted',v)
 bins.append([cutoff,st,ot,v])
pd.DataFrame(bins,columns='pct within between adjusted_between'.split()).to_csv(out/'bins.csv',index=False)

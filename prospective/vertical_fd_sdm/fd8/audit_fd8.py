"""Independent numerical replay of FD8 summaries and interval extrema."""
from pathlib import Path
import pandas as pd,numpy as np,itertools,json,hashlib
from scipy.stats import binom
from scipy.optimize import brentq
from scipy.special import expit,logit
P=Path(__file__).resolve().parent;O=P/'results'; R=P.parent/'fd4/results'
a=pd.read_csv(O/'panel_compatibility.csv');b=pd.read_csv(O/'pair_scores.csv');c=pd.read_csv(O/'repeated_pair_scores.csv');s=pd.read_csv(O/'compatibility_summary.csv');ps=pd.read_csv(O/'pair_summary.csv');rs=pd.read_csv(O/'repeated_pair_summary.csv');source=pd.read_csv(R/'source_support.csv');pred=pd.read_csv(R/'primary_predictions.csv').query("mode=='uncalibrated'");wide=pred.pivot(index=['forest','condition','species'],columns='model',values='predicted').reset_index();source=source.merge(wide,on=['forest','condition','species']);checks=0;maxerr=0.
def eq(x,y,tol=1e-9):
 global checks,maxerr
 if np.isinf(x) or np.isinf(y):assert x==y;checks+=1;return
 if np.isnan(x) or np.isnan(y):assert np.isnan(x) and np.isnan(y);checks+=1;return
 err=abs(x-y);assert err<tol,(x,y,err);checks+=1;maxerr=max(maxerr,err)
def interval(y,n,alpha):
 # Independent inversion of binomial tails, rather than beta quantile.
 lo=0 if y==0 else brentq(lambda p:binom.sf(y-1,n,p)-alpha/2,0,1,xtol=1e-15)
 hi=1 if y==n else brentq(lambda p:binom.cdf(y,n,p)-alpha/2,0,1,xtol=1e-15)
 return logit(lo),logit(hi)
cache={}
for (setting,ci),g in a.groupby(['setting','interval']):
 pset=g[['forest','condition']].drop_duplicates();q=source.merge(pset,on=['forest','condition']);q=q[q.n>=(10 if setting=='count10' else 5)];q=q[q.novel_genus] if setting=='novel_genus' else q
 for (f,cond),x in q.groupby(['forest','condition']):
  alpha=.05/(len(q) if ci=='global' else len(x));v={r.species:(*interval(r.high,r.n,alpha),logit((r.high+.5)/(r.n+1)),*[logit(getattr(r,m)) for m in ['P0','P2','P3']]) for r in x.itertuples()};cache[setting,ci,f,cond]=v
  for row in g[(g.forest==f)&(g.condition==cond)].itertuples():
   k=['P0','P2','P3'].index(row.model)+3
   # Enumerate all ordered species pairs, including self for exact maximum interval gap.
   gap=max(0.,max(v1[0]-v1[k]-v2[1]+v2[k] for v1 in v.values() for v2 in v.values()));point=max(abs(v1[2]-v1[k]-v2[2]+v2[k]) for v1 in v.values() for v2 in v.values());eq(row.K_interval,np.exp(gap/2));eq(row.K_point,np.exp(point/2));
for row in b.itertuples():
 v=cache[row.setting,row.interval,row.forest,row.condition];x,y=v[row.s1],v[row.s2];eq(row.lower,x[0]-y[1]);eq(row.upper,x[1]-y[0]);eq(row.point,x[2]-y[2]);d=1 if row.lower>2*np.log(row.K) else -1 if row.upper< -2*np.log(row.K) else 0;eq(row.direction,d);k=['P0','P2','P3'].index(row.model)+3;pr=x[k]-y[k];score=(.5 if abs(pr)<=1e-12 else float(np.sign(pr)==d)) if d else np.nan;eq(row.score,score)
for row in c.itertuples():
 v=cache[row.setting,row.interval,row.forest1,row.condition1];w=cache[row.setting,row.interval,row.forest2,row.condition2];x,y=v[row.s1],v[row.s2];p,q=w[row.s1],w[row.s2];lo=x[0]-y[1]-p[1]+q[0];hi=x[1]-y[0]-p[0]+q[1];eq(row.lower,lo);eq(row.upper,hi);eq(row.point,x[2]-y[2]-p[2]+q[2]);eq(row.direction,1 if lo>4*np.log(row.K) else -1 if hi< -4*np.log(row.K) else 0)
for row in s.itertuples():
 g=a[(a.setting==row.setting)&(a.interval==row.interval)&(a.model==row.model)].copy();z=g.K_interval<=row.K+1e-12;eq(row.compatible_panels,z.sum());eq(row.forest_equal_compatible,g.assign(z=z).groupby('forest').z.mean().mean());eq(row.median_K_interval,g.K_interval.median());eq(row.median_K_point,g.K_point.median())
for row in ps.itertuples():
 g=b[(b.setting==row.setting)&(b.interval==row.interval)&(b.model==row.model)&(b.K==row.K)];h=g[g.direction!=0];eq(row.pairs,len(g));eq(row.robust_pairs,len(h));eq(row.forest_equal_concordance,h.groupby(['forest','condition']).score.mean().groupby('forest').mean().mean())
for row in rs.itertuples():
 g=c[(c.setting==row.setting)&(c.interval==row.interval)&(c.K==row.K)];h=g[g.direction!=0];eq(row.instances,len(g));eq(row.robust_instances,len(h));eq(row.forest_pair_equal_robust,g.assign(z=g.direction!=0).groupby(['forest1','forest2']).z.mean().mean())
result=dict(status='PASS',independent_checks=checks,max_error=maxerr,scope='Binomial tail inversion, ordered-pair extrema, pair differences, all exported summaries; same input counts, not independent field evidence.');(O/'audit.json').write_text(json.dumps(result,indent=2)+'\n');print(result)

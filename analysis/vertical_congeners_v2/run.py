import numpy as np,pandas as pd,sqlite3,base64,io,zipfile,hashlib,sys
from pathlib import Path
here=Path(__file__).resolve().parent
out=Path(sys.argv[1]) if len(sys.argv)>1 else here/'results'
out.mkdir(parents=True,exist_ok=True)
src=here.parents[1]/'prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
blob=base64.b64decode(src.read_bytes()) if src.exists() else (here/'frozen.zip').read_bytes()
assert hashlib.sha256(blob).hexdigest()=='41092c1894087935411b2d6e588acee608687cc80ae92c0ee10358c5f3938bd2'
z=zipfile.ZipFile(io.BytesIO(blob))
db=sqlite3.connect(':memory:');db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
q=pd.read_csv(here.parent/'vertical_congeners_v1/results/comparisons.csv').query('clean and pct<=5').copy()
spp=sorted(set(q.low)|set(q.high))
x=pd.read_sql('select * from trait_source_values',db)
x['k']=x.source+'_'+x.source_field
t=x.pivot(index='taxon_key',columns='k',values='numeric_value').reindex(spp)
from itertools import permutations,product
from scipy.stats import rankdata
assert len(q)==23 and q.pair.nunique()==10
food=[k for k in t if k.startswith('functional_det_')]
assert len(food)==10
diet=t[food].dropna()/100
assert np.allclose(diet.sum(axis=1),1)
t['plant']=diet.filter(regex='fruit|nect|seed|plantother').sum(axis=1)
t['mixedPF']=t.jdf_PF.fillna(t.functional_PF)
t[food+['plant','jdf_PF','functional_PF','mixedPF','functional_Band','functional_duration']].to_csv(out/'species.csv')
e=pd.read_csv(here.parent/'vertical_congeners_v1/results/external.csv').query('clean and pct<=5').copy()
e[['low','high']]=e.pair.str.split('|',regex=False,expand=True)
e['gap']=e.uH-e.uL
assert set(e.pair)<=set(q.pair)
summary=[];detail=[];loo=[]
def avg(d,k):
 return d.groupby(['pair','forest'])[k].mean().groupby(level=0).mean()
def gen(p):return p.split('_')[0]
def test(d,v):
 parts=[]
 for g,b in d.groupby('genus'):
  names=sorted(set(b.low)|set(b.high))
  vals=[]
  for perm in permutations(v.loc[names]):
   m=dict(zip(names,perm))
   vals.append(np.mean([np.sign(m[i.high]-m[i.low])*i.sign for i in b.itertuples()]))
  parts.append(vals)
 null=np.array(list(product(*parts))).mean(1)
 return np.mean(abs(null)>=abs(null[0])-1e-10)
def rho(x,y):
 a,b=rankdata(x),rankdata(y)
 a-=a.mean();b-=b.mean()
 scale=np.linalg.norm(a)*np.linalg.norm(b)
 if scale==0:return np.nan,np.nan
 r=a@b/scale
 return r,np.mean(abs(np.array(list(permutations(a)))@b)>=abs(a@b)-1e-10)
for subset,h in [('primary',q),('capture',q[q.method=='capture']),('min10',q[q.n>=10]),('supplement',e)]:
 h=h.copy()
 h['size']=abs(h.gap)
 for k,mult in [('jdf_PF',-1),('plant',1),('functional_Band',-1),('functional_duration',1),('mixedPF',-1)]:
  v=t[k]*mult
  d=h[h.low.isin(v.dropna().index)&h.high.isin(v.dropna().index)].copy()
  if d.empty:continue
  d['diff']=d.high.map(v)-d.low.map(v)
  d['dist']=[abs(diet.loc[i.high]-diet.loc[i.low]).sum()/2 if k=='plant' else abs(np.log(v[i.high]/v[i.low])) for i in d.itertuples()]
  d['match']=np.sign(d['diff'])*d.score
  f=d[(d.score!=0)&(d['diff']!=0)]
  b=d.drop_duplicates('pair').set_index('pair')[['low','high','diff','dist']].copy()
  b['genus']=b.index.map(gen)
  b['abs_gap']=avg(d,'size')
  b['sign']=avg(f,'score')
  b['accuracy']=(1+avg(f,'match'))/2
  b['digit_accuracy']=(1+b.sign)/2
  b['n_rows']=d.groupby('pair').size()
  b['hits']=d['match'].gt(0).groupby(d.pair).sum()
  b['scored']=d['match'].ne(0).groupby(d.pair).sum()
  detail.append(b.assign(subset=subset,trait=k))
  a=b.dropna(subset=['sign'])
  g=a.groupby('genus')[['accuracy','digit_accuracy']].mean()
  s=b.groupby('genus')[['dist','abs_gap']].mean()
  r,p=rho(s.dist,s.abs_gap) if len(s)>=3 else (np.nan,np.nan)
  summary.append([subset,k,len(b),sum(b.dist>0),len(a),len(g),len(f),sum(f['match']>0),sum(f.score>0),g.accuracy.mean(),g.digit_accuracy.mean(),test(a,v) if len(g)>=3 else np.nan,len(s),r,p])
  if subset=='primary' and len(g)>=3:
   for j in g.index:
    loo.append([k,j,g.drop(j).accuracy.mean(),g.drop(j).digit_accuracy.mean()])
pd.concat(detail).to_csv(out/'pair_traits.csv')
pd.DataFrame(loo,columns=['trait','excluded','accuracy','digit_accuracy']).to_csv(out/'omit_genus.csv',index=False)
res=pd.DataFrame(summary,columns='subset trait complete different scored_pairs scored_genera rows hits digit_hits balanced digit_balanced p_sign distance_genera rho p_distance'.split())
res.to_csv(out/'summary.csv',index=False)
print(res.round(3).to_string(index=False))
v=-t.jdf_PF
j=q[q.low.isin(v.dropna().index)&q.high.isin(v.dropna().index)].copy()
j['pred']=np.sign(j.high.map(v)-j.low.map(v))
j['advantage']=j.pred*j.gap
j['same_diet']=[(diet.loc[i.high]==diet.loc[i.low]).all() if {i.low,i.high}<=set(diet.index) else np.nan for i in j.itertuples()]
j.to_csv(out/'pf_rows.csv',index=False)
rows=[]
for label,h in [('all',j),('same_diet',j[j.same_diet.eq(True)]),('opposite',j[j.pred<0]),('gap_ge_10pp',j[j.gap.abs()>=.1]),('omit_artibeus',j[j.gL.str.lower()!='artibeus'])]:
 b=h.drop_duplicates('pair').set_index('pair')[['low','high','pred']].copy()
 b['genus']=b.index.map(gen)
 b['sign']=avg(h,'gap')
 m=(b.sign*b.pred).groupby(b.genus).mean()
 rows.append([label,len(m),len(b),len(h),sum(h.score!=0),sum(h.advantage>0),sum(h.score>0),m.mean(),test(b,v) if len(m)>=3 and label!='opposite' else np.nan])
checks=pd.DataFrame(rows,columns='subset genera pairs rows scored hits digit_hits balanced_signed_gap p_gap'.split())
checks.to_csv(out/'pf_checks.csv',index=False)
print(checks.to_string(index=False))

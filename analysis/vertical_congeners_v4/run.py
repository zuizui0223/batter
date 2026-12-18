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
x=pd.read_sql('select * from trait_source_values',db)
x['k']=x.source+'_'+x.source_field
t=x.pivot(index='taxon_key',columns='k',values='numeric_value')
t['mass']=t.functional_analysis_mass_g.fillna(t['conenna_body.mass'])
t['wing']=(t.digits_LD3/t.digits_LD5).mask(t.index.isin(x[(x.source=='digits')&(x.source_flag=='suspect')].taxon_key))
t['pf']=1/t.jdf_PF
a=pd.read_csv(z.open('pair_decisions_v09.csv')).query('count_total>=5 and effort_ratio>0').dropna(subset=['taxon_key','genus'])
a['u']=a.upper_count/(a.upper_count+a.lower_count*a.effort_ratio)
a=a.rename(columns={'taxon_key':'sp','panel_id':'panel','landscape_id':'forest','count_total':'n'})
assert not a.duplicated(['panel','sp']).any()
a=a[['forest','panel','genus','method','sp','n','u','effort_ratio']]
b=a.merge(a,on=['forest','panel','genus','method'],suffixes=('1','2')).query('sp1<sp2').copy()
assert np.allclose(b.effort_ratio1,b.effort_ratio2)
b['pair']=b.sp1+'|'+b.sp2
b['gap']=b.u2-b.u1
for k in ['mass','wing','pf']:
 b[k]=np.log(b.sp2.map(t[k])/b.sp1.map(t[k]))
b['pct']=100*np.expm1(abs(b.wing))
t['mixed']=t.jdf_PF.fillna(t.functional_PF).fillna(t['conenna_peak.f'])
t['flag']=t.index.isin(x[x.source_flag.astype(str)=='True'].taxon_key)
for k in ['mixed','functional_PF']:
 b[k]=np.log(b.sp1.map(t[k])/b.sp2.map(t[k]))
b['flag']=b.sp1.map(t.flag).astype("boolean").fillna(True)|b.sp2.map(t.flag).astype("boolean").fillna(True)
b.to_csv(out/'screen.csv',index=False)
t[['jdf_PF','functional_PF','conenna_peak.f','mixed','mass','wing','flag']].to_csv(out/'traits.csv')
import collections
def weights(d):
 keys=list(zip(d.genus,d.pair,d.forest))
 n=collections.Counter(keys)
 f=collections.Counter(p for g,p,l in n)
 g=collections.Counter(p.split('_')[0] for p in f)
 assert all(i==p.split('_')[0] for i,p,l in n)
 return np.array([1/(n[i,p,l]*f[p]*g[i]) for i,p,l in keys])
def fit(d,cols):
 w=weights(d)**.5
 v=d[cols].values*w[:,None]
 if np.linalg.matrix_rank(v)<len(cols):return np.full(len(cols),np.nan)
 return np.linalg.lstsq(v,d.gap.values*w,rcond=None)[0]
rows=[];audit=[]
def analyze(name,d,wing=True,field='pf'):
 d=d.dropna(subset=['mass',field]+(['wing'] if wing else [])).copy()
 d['freq']=d[field]
 base=['mass','wing'] if wing else ['mass']
 full=base+['freq']
 z=d.gap*d.freq
 s=d[z!=0]
 sign=np.average((s.gap*s.freq>0).astype(float),weights=weights(s))
 row=[name,len(d),d.pair.nunique(),d.genus.nunique(),d.forest.nunique(),sum(z>0),len(s),sign,-100*np.log(.9)*fit(d,full)[-1]]
 for mode in ['genus','joint']:
  for (g,f),h in d.groupby(['genus','forest']):
   train=d[(d.genus!=g)&((mode=='genus')|(d.forest!=f))]
   for k,cols in [('base',base),('full',full)]:
    d.loc[h.index,k]=h[cols].values@fit(train,cols)
  valid=d.dropna(subset=['base','full'])
  w=weights(valid)
  row.extend([len(valid)]+[100*np.average(abs(valid.gap-valid[k]),weights=w) for k in ['base','full']]+[sum(valid[k]*valid.gap>0) for k in ['base','full']]+[sum(valid.gap!=0),100*np.average(abs(valid.gap),weights=w)])
  audit.append(d[['panel','genus','pair','forest','gap','base','full']].assign(sample=name,mode=mode))
 rows.append(row)
for k in (5,10,15,np.inf):
 analyze(str(k),b[b.pct<=k])
analyze('capture',b[b.method=='capture'])
analyze('no_artibeus',b[b.genus!='artibeus'])
analyze('mixed_wing',b,True,'mixed')
for name,d in [('broad',b),('unflagged',b[~b.flag]),('capture_broad',b[b.method=='capture']),('new_genera',b[~b.genus.isin(b[b.pf.notna()].genus)]),('min10',b[(b.n1>=10)&(b.n2>=10)])]:
 analyze(name,d,False,'mixed')
analyze('functional_only',b,False,'functional_PF')
cols='sample rows pairs genera forests wins scored balanced adjusted_pp'.split()+[m+'_'+k for m in ('genus','joint') for k in 'n base full base_hits full_hits scored zero'.split()]
r=pd.DataFrame(rows,columns=cols)
r.to_csv(out/'summary.csv',index=False)
pd.concat(audit).to_csv(out/'predictions.csv',index=False)
print(r.iloc[:,[0,1,2,3,4,5,6,7,8,10,11,16,17,18,19,20,21,22]].round(2).to_string(index=False))
from itertools import product
grows=[]
for name,h,k in [('near',b[b.pct<=5],'pf'),('all_wing',b.dropna(subset=['wing']),'pf'),('broad',b,'mixed'),('functional',b,'functional_PF')]:
 h=h.dropna(subset=[k,'mass']).copy()
 h['hit']=np.sign(h[k]*h.gap)
 h=h[h.hit!=0]
 s=h.groupby(['genus','pair','forest']).hit.mean().groupby(level=[0,1]).mean().groupby(level=0).mean()
 p=np.mean(abs(np.array(list(product([-1,1],repeat=len(s))))@s.values)>=abs(s.sum())-1e-9)
 for g,u in h.groupby('genus'):
  grows.append([name,g,len(u),sum(u.hit>0),u.pair.nunique(),(1+s[g])/2,p])
pd.DataFrame(grows,columns='sample genus scored hits pairs balanced genus_signflip_p'.split()).to_csv(out/'genus.csv',index=False)
assert list(r.pairs[:4])==[7,8,9,10] and r.wins.iloc[0]==11

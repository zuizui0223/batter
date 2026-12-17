"""Exploratory, forest-level synthesis of BatVerticalDB v13. Python 3.12."""
from pathlib import Path
import base64,hashlib,io,sqlite3,zipfile,sys
import pandas as pd,numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import rankdata,t
here=Path(__file__).resolve().parent
out=Path(sys.argv[1]) if len(sys.argv)>1 else here/'results'
out.mkdir(exist_ok=True,parents=True)
src=here.parents[1]/'prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
blob=base64.b64decode(src.read_bytes()) if src.exists() else (here/'frozen.zip').read_bytes()
assert hashlib.sha256(blob).hexdigest()=='41092c1894087935411b2d6e588acee608687cc80ae92c0ee10358c5f3938bd2'
z=zipfile.ZipFile(io.BytesIO(blob))
db=sqlite3.connect(':memory:');db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
x=pd.read_sql('SELECT * FROM trait_source_values',db)
x['key']=x.source+'_'+x.source_field
a=pd.read_csv(z.open('pair_decisions_v09.csv')).query('count_total>=5 and effort_ratio>0').copy()
a=a.join(x.pivot(index='taxon_key',columns='key',values='numeric_value'),on='taxon_key')
a=a.rename(columns={'landscape_id':'forest','panel_id':'panel','taxon_key':'sp','functional_Band':'Bandwidth','plant_diet_fraction':'Plant','functional_adult_mass_g':'Mass','functional_WL_N_m2':'Loading'})
assert (len(a),a.forest.nunique(),a.sp.nunique())==(382,27,138)
print(a[a.sp.isna()][["forest","pair_id"]]); a=a.dropna(subset=["sp"]).copy()
assert not a.duplicated(['panel','sp']).any() and (a.upper_count+a.lower_count==a.count_total).all()
a['u']=a.upper_count/(a.upper_count+a.lower_count*a.effort_ratio)
a['Digits']=a.digits_LD3/a.digits_LD5
a['JDF']=a.LD3/a.LD5
traits=['Order','Digits','Bandwidth','PF','Plant','AR','FL','Mass','Loading','JDF']
def ref(d):
 d=d.copy()
 v=d.groupby(['method','forest','sp']).u.mean().reset_index()
 g=v.groupby(['method','sp']).u
 v['Order']=(g.transform('sum')-v.u)/(g.transform('size')-1)
 return d.merge(v.drop(columns='u'),on=['method','forest','sp'],validate='many_to_one')
def corr(x,y):
 r=rankdata(x);s=rankdata(y);r-=r.mean();s-=s.mean()
 return np.clip((r@s)/np.sqrt((r@r)*(s@s)),-1,1)
def panels(d,items):
 rows=[]
 for (f,p,m),b in d.groupby(['forest','panel','method']):
  for k in items:
   g=b.dropna(subset=[k,'u'])
   nx,ny=g[k].nunique(),g.u.nunique()
   r=corr(g[k],g.u) if min(nx,ny)>=2 else np.nan
   rows.append([k,f,p,m,len(g),nx,ny,r,'|'.join(sorted(g.sp))])
 return pd.DataFrame(rows,columns='trait forest panel method n nx ny rho species'.split())
def eligible(q,n=5,distinct=3):
 return q[(q.n>=n)&(q.nx>=distinct)&(q.ny>=distinct)].copy()
def forests(q,cap=.99):
 q=q.copy();q['w']=(q.n-3)/1.06
 q['wz']=q.w*np.arctanh(q.rho.clip(-cap,cap))
 h=q.groupby(['trait','forest']).agg(w=('w','sum'),wz=('wz','sum'),panels=('n','size'),raw=('rho','mean')).reset_index()
 h['z']=h.wz/h.w;h['v']=1/h.w;h['rho']=np.tanh(h.z)
 return h
def reml(b):
 y=b.z.to_numpy();v=b.v.to_numpy();n=len(v)
 def obj(tau):
  w=1/(v+tau)
  return np.log(v+tau).sum()+np.log(w.sum())+w@((y-np.average(y,weights=w))**2)
 tau=min([0,minimize_scalar(obj,bounds=(0,30),method='bounded',options={'xatol':1e-10}).x],key=obj)
 w=1/(v+tau);mu=np.average(y,weights=w)
 se=np.sqrt(max(1,w@((y-mu)**2)/(n-1))/w.sum())
 ci=t.ppf(.975,n-1)*se;pi=t.ppf(.975,n-2)*np.sqrt(tau+se**2)
 Q=((y-np.average(y,weights=1/v))**2/v).sum()
 return [n,sum(y>1e-12),sum(y< -1e-12),*np.tanh([mu,mu-ci,mu+ci,mu-pi,mu+pi]),tau,max(0,1-(n-1)/max(Q,1e-12)),b.raw.mean()]
d=ref(a);p=panels(d,traits);q=eligible(p)
p['included']=p.index.isin(q.index);p.to_csv(out/'panels.csv',index=False)
h=forests(q);h.to_csv(out/'forests.csv',index=False)
res=[]
def collect(name,b,cap=.99):
 for k,g in forests(b,cap).groupby('trait'):
  if len(g)>=3:res.append([name,k,*reml(g)])
collect('primary',q)
for m in ['capture','acoustic']:collect(m,q[q.method==m])
collect('min4',eligible(p,4));collect('min4_2levels',eligible(p,4,2));collect('min4_no_perfect',eligible(p[p.rho.abs()<.999999],4))
collect('no_perfect',q[q.rho.abs()<.999999]);collect('cap95',q,.95)
collect('min10records',eligible(panels(ref(a.query('count_total>=10')),traits)))
clean=d.copy()
for col,field in [('Digits','digits_LD3'),('Bandwidth','functional_Band'),('Mass','functional_adult_mass_g'),('Loading','functional_WL_N_m2')]:
 clean.loc[clean.sp.isin(x.loc[(x.key==field)&x.source_flag.isin(['True','suspect']),'taxon_key']),col]=np.nan
collect('no_flags',eligible(panels(clean,traits)))
for k in ['Digits','Bandwidth','Plant','PF']:
 b=d.dropna(subset=['Digits','Bandwidth','Plant','PF'])
 collect('common',eligible(panels(b,[k])))
for f in sorted(a.forest.unique()):
 collect('omit_'+f,eligible(panels(ref(a[a.forest!=f]),traits)))
tab=pd.DataFrame(res,columns='model trait forests pos neg rho lower upper pred_lo pred_hi tau2 I2 raw'.split())
tab.to_csv(out/'summary.csv',index=False)
print(tab.query("model=='primary'").round(3).to_string(index=False))
print(tab.query("model in ['capture','acoustic','min4','common','no_flags'] and trait in ['Digits','Bandwidth','Order','Plant']")[['model','trait','forests','rho','lower','upper']].round(3).to_string(index=False))
# Diagnostic reconstruction only. Forest-method strata are not independent sites.
split=q.assign(forest=q.forest+'|'+q.method)
old={'Order':(21,.70),'Digits':(16,.46),'Bandwidth':(16,-.29),'PF':(12,-.37),'Plant':(11,-.09),'AR':(12,.45),'FL':(12,0),'Mass':(22,.02)}
audit=[]
for k,(count,r0) in old.items():
 b=q[q.trait==k];m=forests(split[split.trait==k])
 assert len(m)==count
 audit.append([k,count,r0,len(m),reml(m)[3],b.forest.nunique(),','.join(sorted(b.groupby('forest').method.nunique().loc[lambda v:v>1].index))])
audit=pd.DataFrame(audit,columns='trait memo_n memo_rho method_units method_rho sites dual'.split())
print(audit.round(3).to_string(index=False));audit.to_csv(out/'reconciliation.csv',index=False)
# Species-label randomisation with one shared reassignment across all panels.
def ranks(m):
 r=rankdata(m,axis=1);r-=r.mean(1,keepdims=True)
 return r/np.maximum(1e-14,np.linalg.norm(r,axis=1,keepdims=True))
rng=np.random.default_rng(170612)
ans=[]
for k in ['Digits','Bandwidth','PF','Plant','AR','FL','Mass','Loading']:
 m=q[q.trait==k];b=d[d.panel.isin(m.panel)].dropna(subset=[k])
 u=b.drop_duplicates('sp').set_index('sp')[k]
 assert b.groupby('sp')[k].nunique().max()==1
 vals=np.vstack([u.values,rng.permuted(np.tile(u.values,(9999,1)),axis=1)])
 w=1/(m.groupby('forest').panel.transform('size')*m.forest.nunique())
 stat=np.zeros(len(vals))
 for idx,row in m.iterrows():
  v=b[b.panel==row.panel]
  stat+=w.loc[idx]*(ranks(vals[:,u.index.get_indexer(v.sp)])@ranks(v.u.values[None,:])[0])
 assert abs(stat[0]-h[h.trait==k].raw.mean())<1e-8
 ans.append([k,len(u),stat[0],*np.quantile(stat[1:],[.025,.975]),(1+(np.abs(stat[1:])>=abs(stat[0])-1e-12).sum())/len(stat)])
s=pd.DataFrame(ans,columns='trait taxa equal_forest_rho null_lo null_hi p_two_sided'.split()).sort_values('p_two_sided')
s['holm']=np.minimum(1,np.maximum.accumulate(s.p_two_sided.values*np.arange(len(s),0,-1)))
print(s.round(4).to_string(index=False));s.to_csv(out/'permutation.csv',index=False)
# Pairwise gaps. Distances are defined before shuffling. Keep all species
# per eligible panel, and assign a zero score for a constant permuted vector.
def holm(df):
 df=df.sort_values('p')
 df['holm']=np.minimum(1,np.maximum.accumulate(df.p.values*np.arange(len(df),0,-1)))
 return df
rng=np.random.default_rng(3427);ans=[];gaprows=[]
for k in ['Digits','Bandwidth','Plant','Diet10']:
 food=[i for i in a.columns if i.startswith('det_')]
 cols=food if k=='Diet10' else [k]
 b=d.dropna(subset=cols)
 u=b.drop_duplicates('sp').set_index('sp')[cols].to_numpy()
 if k=='Diet10':
  assert np.allclose(u.sum(1),100)
  u=u/200
 elif k!='Plant':u=np.log(u)
 dist=np.abs(u[:,None,:]-u[None,:,:]).sum(2)
 ind=b.drop_duplicates('sp').set_index('sp').index
 perm=np.vstack([np.arange(len(ind)),rng.permuted(np.tile(np.arange(len(ind)),(4999,1)),axis=1)])
 scores={}
 for (f,panel),v in b.groupby(['forest','panel']):
  if len(v)<5 or v.u.nunique()<3:continue
  ii,jj=np.triu_indices(len(v),1)
  y=np.abs(v.u.values[ii]-v.u.values[jj])
  loc=ind.get_indexer(v.sp)
  if np.unique(dist[loc[ii],loc[jj]]).size<2:continue
  yy=ranks(y[None,:])[0]
  vals=np.concatenate([ranks(dist[j[:,ii],j[:,jj]])@yy for j in np.array_split(perm[:,loc],25)])
  scores.setdefault(f,[]).append(vals)
  gaprows.append([k,f,panel,len(v),len(ii),vals[0]])
 arr=np.stack([np.mean(v,axis=0) for v in scores.values()])
 r=arr.mean(0)
 ans.append([k,len(arr),sum(arr[:,0]>0),r[0],*np.quantile(r[1:],[.025,.975]),(1+(np.abs(r[1:])>=abs(r[0])-1e-12).sum())/len(r)])
gap=holm(pd.DataFrame(ans,columns='trait forests positive rho null_lo null_hi p'.split()))
gap.to_csv(out/'gap.csv',index=False);print(gap.round(4).to_string(index=False))
pd.DataFrame(gaprows,columns='trait forest panel species pairs rho'.split()).to_csv(out/'gap_panels.csv',index=False)

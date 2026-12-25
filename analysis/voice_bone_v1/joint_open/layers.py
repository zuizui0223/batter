"""Refit rank7 with v1.1 traits. Separate withheld forests from reference projections."""
import os
from current import *
from v12_sensitivity import b
OUT=H / "dedup" if "--dedup" in sys.argv else H
OUT.mkdir(exist_ok=True)
cwd=os.getcwd()
os.chdir(HERE/'rank7')
sys.path.insert(0,os.getcwd())
import rank7 as r
os.chdir(cwd)
from scipy.spatial.distance import pdist,squareform
src=read('forest_species')
keys=src.set_index(['panel','name_original']).accepted_key
assert keys.index.is_unique
x=r.d[~r.d.p.str.contains('A[+]:erasmy|A:Madre_Selva_2012')].copy()
x['s']=keys.reindex(pd.MultiIndex.from_arrays([x.p,x.s])).values
assert x.s.notna().all() and not x.duplicated(['p','s']).any()
for k in ['lr','lb']:x[k]=x.s.map(t[k])
if '--dedup' in sys.argv:
 j=(x.f=='BDFFP')&(x.method=='acoustic')
 assert set(x.loc[j,'s'])<=set(b.index)
 for col,q in [('lower',b.lower),('upper',b.upper),('u',b.upper),('n',b.sum(1)),('q',b.upper/b.sum(1))]:
  x.loc[j,col]=x.loc[j,'s'].map(q)
 assert (x.loc[j,'r']==1).all()
x['both']=x.lr.notna()&x.lb.notna()
cols7=['layer'+str(i) for i in range(7)]
out=[]
for f in sorted(x.f.unique()):
 tr=x[x.f!=f];te=x[x.f==f]
 for m in ['history','joint']:
  v,_=r.fit(tr,te,m)
  out.append(v.assign(model=m))
o=pd.concat(out,ignore_index=True)
assert np.allclose(o[cols7].sum(axis=1),1)
o.to_csv(OUT/'held7.csv.gz',compression={'method':'gzip','mtime':0},index=False,float_format='%.9g')
# Full fit at neutral structural settings, no local observations or panel intercept.
ref=x[x.method=='capture'].drop_duplicates('s').copy()
ref['f']='reference';ref['p']='reference'
ref,_=r.fit(x,ref,'joint')
ref=ref.set_index('s')[cols7]
ref.to_csv(OUT/'reference7.csv',float_format='%.9g')
t['log_wl']=np.log(t.wing_loading_N_m2)
t['log_peak']=np.log(t.peak_frequency_khz)
t['log_dur']=np.log(t.call_duration_ms)
t['food']=t.tree_fruit_share.where(t.tree_fruit_records>=5)
axes={'flight':['lr','aspect_ratio','log_wl'],'sound':['lb','log_peak','log_dur'],'diet':['diet_invertebrate_pct','diet_fruit_pct','diet_nectar_pct'],'fruit':['food']}
def rao(M,D):
 W=M/M.sum(1,keepdims=True)
 return ((W@D)*W).sum(1)
root=HERE.parent
grid=pd.read_csv(root/'fd_map_v1/results/map.csv').set_index('id')[['lon0','lon1','lat0','lat1']]
L=pd.read_csv(root/'map3d_check/lists.csv.gz').set_index('id').loc[grid.index]
sp=pd.read_csv(root/'map3d_check/species.csv.gz').set_index('taxon_id').species
lookup=src.groupby('analysis_name').accepted_key.first().to_dict()
taxa={i:lookup.get(s,s) for i,s in sp.items()}
lists=[{taxa[i] for i in map(int,v.split())} for v in L.taxa]
tests=[];maps=[]
for axis,variables in axes.items():
 d=t.loc[sorted(x.s.unique()),variables].dropna()
 assert np.isfinite(d).all().all()
 Z=(d-d.min())/(d.max()-d.min())
 dist=pd.DataFrame(squareform(pdist(Z,'cityblock'))/len(variables),index=d.index,columns=d.index)
 for (model,f,p,method),g in o[o.s.isin(d.index)].groupby(['model','f','p','method']):
  if len(g)<5 or g.q.sum()<=0 or (1-g.q).sum()<=0:continue
  D=dist.loc[g.s,g.s].values
  if not D.any():continue
  obs,pre=[np.diff(rao(np.stack([a,1-a]),D))[0] for a in [g.q.values,g.pred.values]]
  tests.append([axis,model,f,p,method,len(g),obs,pre,*rao(g[cols7].values.T,D)])
 k=ref.index.intersection(d.index)
 M=np.array([[s in l for s in k] for l in lists],float)
 mask=M.sum(1)>=5
 v=grid[mask].copy()
 v['axis']=axis;v['n']=M[mask].sum(1).astype(int)
 for j in cols7:v[j]=rao(M[mask]*ref.loc[k,j].values,dist.loc[k,k].values)
 print(axis,len(k),len(v))
 maps.append(v)
pd.concat(maps).to_csv(OUT/'map7.csv.gz',compression={'method':'gzip','mtime':0},float_format='%.8g')
u=pd.DataFrame(tests,columns=['axis','model','forest','panel','method','n','observed','predicted']+cols7)
u.to_csv(OUT/'fd7.csv',index=False)
summary=[]
for key,h in u.groupby(['axis','method','model']):
 b=h.groupby('forest')[['observed','predicted']].mean()
 summary.append([*key,len(b),int((b.observed*b.predicted>0).sum()),b.observed.corr(b.predicted,method='spearman'),(b.observed-b.predicted).abs().mean(),b.observed.abs().mean()])
pd.DataFrame(summary,columns=['axis','method','model','forests','sign_match','rho','mae','zero_mae']).to_csv(OUT/'validation.csv',index=False)

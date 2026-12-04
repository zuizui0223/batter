"""FD12 broad trophic FD with fixed FD2 height profiles, no refit.
Use pinned original source archives and FD2 code. Run: python run_macro.py /mnt/data.
"""
import io,sys,json,hashlib,zipfile,pathlib,importlib.util,math
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
import rasterio
from rasterio.transform import Affine
ROOT=pathlib.Path(__file__).resolve().parent;DATA=pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else pathlib.Path('/mnt/data');OUT=ROOT/'results';OUT.mkdir(exist_ok=True)
PINS={'bat_vertical_fd_FD2.zip':'82287ee0eebc3529c75611a3313ce35b75e0be57dee29fabf7cf21e85516d7d8','global-acoustic-traits-329.zip':'81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4','fd12-source-intake.zip':'30f7523c5ecc41ac00ef92155a696c88c3e120608133b5a282d5887a06cc50c5','fd12-elton-pinned.zip':'808eaa4121c27eecd969e49aec9f6270de16f44ee0c465f1d145ffdee33ee9cd'}
sha=lambda b:hashlib.sha256(b).hexdigest()
def az(n):
 p=DATA/n;assert hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==PINS[n],n
 a=zipfile.ZipFile(p);assert a.testzip() is None;return a
norm=lambda s:s.str.strip().str.lower().str.replace(r'\s+','_',regex=True)
checks=0;maxerr=0.
def close(a,b,tol=1e-10):
 global checks,maxerr
 a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape;assert np.array_equal(np.isnan(a),np.isnan(b));v=np.isfinite(a)&np.isfinite(b);e=float(np.max(np.abs(a[v]-b[v]))) if v.any() else 0.;assert e<=tol,e;checks+=a.size;maxerr=max(maxerr,e)
def avg(v,w=None):
 v=np.asarray(v);ok=np.isfinite(v);return float(np.average(v[ok],weights=None if w is None else np.asarray(w)[ok])) if ok.any() else None
def rho(x,y):
 x,y=np.asarray(x),np.asarray(y);v=np.isfinite(x)&np.isfinite(y);return float(spearmanr(x[v],y[v]).statistic) if v.sum()>=3 and np.ptp(x[v])>1e-12 and np.ptp(y[v])>1e-12 else None
def jac(x,y,ids):
 x,y,ids=np.asarray(x),np.asarray(y),np.asarray(ids);v=np.isfinite(x)&np.isfinite(y);x,y,ids=x[v],y[v],ids[v]
 if len(x)<3 or np.ptp(x)<=1e-12 or np.ptp(y)<=1e-12:return None
 n=math.ceil(len(x)*.1);a=set(ids[np.lexsort((ids,-x))[:n]]);b=set(ids[np.lexsort((ids,-y))[:n]]);return len(a&b)/len(a|b)
def weights(f,k):
 t=f[['region','row','col']].copy();t['br']=t.row//k;t['bc']=t.col//k;blocks=t[['region','br','bc']].drop_duplicates().groupby('region').size();n=t.groupby(['region','br','bc']).region.transform('size');w=1/(t.region.map(blocks).to_numpy()*n.to_numpy());return w/w.sum()
def report(f):
 w5=weights(f,5);w10=weights(f,10);o={'cells':len(f),'regions':f.region.nunique(),'diet_gamma_zero':int((f.T_gamma<=1e-12).sum()),'diet_fraction_defined':int(f.T_fraction.notna().sum()),'all_inv_cells':int(f.all_inv.sum()),'coverage_mean':float(f.coverage.mean())}
 for k in ['F','A','T','I']:
  for v in ['gamma','beta','fraction']:
   c=k+'_'+v;o[c]={'cell':avg(f[c]),'block5':avg(f[c],w5),'block10':avg(f[c],w10)}
 for a,b in [('F','A'),('F','T'),('A','T'),('F','I'),('A','I'),('T','I')]:o[a+'_'+b]={'fraction_rho':rho(f[a+'_fraction'],f[b+'_fraction']),'fraction_hotspot_jaccard':jac(f[a+'_fraction'],f[b+'_fraction'],f.cell),'beta_rho':rho(f[a+'_beta'],f[b+'_beta'])}
 return o
z2=az('bat_vertical_fd_FD2.zip');zA=az('global-acoustic-traits-329.zip');zS=az('fd12-source-intake.zip');zE=az('fd12-elton-pinned.zip')
for x in json.loads(zS.read('receipt.json'))['records']:
 b=zS.read('raw/'+x['file']);assert len(b)==x['bytes'] and sha(b)==x['sha256'] and hashlib.md5(b).hexdigest()==x['md5']
for x in json.loads(zE.read('receipt.json')):
 b=zE.read(x['name']);assert len(b)==x['bytes'] and sha(b)==x['sha256'] and hashlib.md5(b).hexdigest()==x['md5']
work=ROOT/'inputs'/'fd2';work.mkdir(parents=True,exist_ok=True)
for n in ['run.py','b3_subset.json']:(work/n).write_bytes(z2.read(n))
spec=importlib.util.spec_from_file_location('fd2',work/'run.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
tr,r,e,tree,obs=m.load_inputs(DATA);names,M,meta=m.membership(r,e,tr,tree)
b=z2.read('results/relative_profiles_and_fd.npz');assert sha(b)=='db1f25474f132c47101b6a4359cac5e2562fd2f794a1b417bf1ce0bfdfe91edf';a=np.load(io.BytesIO(b),allow_pickle=False);assert np.array_equal(names,a['species']) and np.array_equal(meta.cell,a['cell']);q=a['q'];scen=list(a['scenario_names']);close(q.sum(2),np.ones(q.shape[:2]));ref=scen.index('P3_reference')
fx=np.log(tr[m.COLS]);F=(fx.loc[names].to_numpy()-fx.mean().to_numpy())/fx.std(ddof=0).to_numpy();old=m.evaluate(M,q[ref],cdist(F,F),F);prior=pd.read_csv(z2.open('results/cells.csv'));assert np.array_equal(prior.cell,meta.cell);close(old['fraction'],prior.P3_reference_fraction.to_numpy());print('FD2 replay',len(names),len(meta),flush=True)
el=pd.read_csv(zE.open('MamFuncDat.txt'),sep='\t',encoding='latin1');el=el[el.Scientific.notna()].copy();el['species']=norm(el.Scientific);assert el.species.is_unique and len(el)==5400;el=el.set_index('species');dcols=['Diet-'+s for s in ['Inv','Vend','Vect','Vfish','Vunk','Scav','Fruit','Nect','Seed','PlantO']];ev=el[dcols].apply(pd.to_numeric,errors='coerce');valid=ev.notna().all(1)&ev.ge(0).all(1)&ev.le(100).all(1)&ev.sum(1).eq(100);el['valid']=valid;el['exact_FD2']=el.index.isin(names);el['certainty']=el['Diet-Certainty'];el['primary']=valid&el.certainty.eq('ABC');ep=ev/100
ab=zA.read('candidate_table.csv');assert sha(ab)=='69e15fab346a9c0b49aa7d9829763415a14cb5d1988b80b3223d4d9a3ae4fb74';ac=pd.read_csv(io.BytesIO(ab));ac['species']=norm(ac.Species);ac=ac.set_index('species');assert len(ac)==329 and ac.index.is_unique;ax=np.log(ac[['PF','Band','Call  Dur']].to_numpy(float));assert np.isfinite(ax).all();azs=pd.DataFrame((ax-ax.mean(0))/ax.std(0),index=ac.index)
common0=np.isin(names,el.index[el.primary])&np.isin(names,ac.index);common1=np.isin(names,el.index[el.valid])&np.isin(names,ac.index);assert common0.sum()==146
roster=el.loc[el.exact_FD2,['Scientific','MSWFamilyLatin','Diet-Source','certainty','valid','primary',*dcols]].copy();roster['acoustic']=roster.index.isin(ac.index);roster.to_csv(OUT/'diet_support.csv')
source_counts={'FD2':len(names),'FD10':int(np.isin(names,ac.index).sum()),'elton_exact':len(roster),'valid':int(roster.valid.sum()),'ABC':int(roster.primary.sum()),'ABC_100_inv':int((roster.primary&roster['Diet-Inv'].eq(100)).sum()),'common_ABC':int(common0.sum()),'common_inclusive':int(common1.sum()),'certainty':roster.certainty.value_counts().to_dict()};print('support',source_counts,flush=True)
def distance_set(ix):
 f=F[ix];aa=azs.loc[names[ix]].to_numpy();t=np.sqrt(ep.loc[names[ix]].to_numpy(float))/np.sqrt(2);ds=[cdist(v,v) for v in (f,aa,t)];den=[float(d[np.triu_indices(len(d),1)].mean()) for d in ds];assert min(den)>0
 return {k:(d,v) for k,d,v in zip(['F','A','T'],ds,[f,aa,t])}|{'I':(sum(d/x for d,x in zip(ds,den))/3,np.column_stack([f,aa,t]))},den
def calc(ix,sel,scenario):
 ms=M[sel][:,ix];qq=q[scenario][ix];f=meta.loc[sel].copy();f['n_common']=ms.sum(1);f['coverage']=f.n_common/f.n_species;f['all_inv']=(ms@ep.loc[names[ix],'Diet-Inv'].eq(1).to_numpy(int))==f.n_common.to_numpy();ds,den=distance_set(ix)
 for k,(d,v) in ds.items():
  res=m.evaluate(ms,qq,d,v)
  for col in ['gamma','alpha','beta','fraction']:f[k+'_'+col]=res[col]
 for col in ['gamma','alpha','beta']:close(f['I_'+col].to_numpy(),sum(f[k+'_'+col].to_numpy()/den[i] for i,k in enumerate(['F','A','T']))/3)
 return f,ds,den
n0=M[:,common0].sum(1);n1=M[:,common1].sum(1);support=lambda n,minn,cov:(M.sum(1)>=5)&(n>=minn)&(n/M.sum(1)>=cov);primary=support(n0,5,.5);sets={'primary':(common0,primary),'coverage20':(common0,support(n0,5,.2)),'min3':(common0,support(n0,3,.5)),'include_D1_D2':(common1,support(n1,5,.5))}
frames={};summary={}
for name,(ix,s) in sets.items():
 f,ds,den=calc(ix,s,ref);frames[name]=f;summary[name]=report(f);summary[name]['distinct_pair_distance_means']=den;summary[name]['species_in_cells']=int(M[s][:,ix].any(0).sum());print(name,summary[name]['cells'],summary[name]['diet_gamma_zero'],flush=True)
f=frames['primary'];f.to_csv(OUT/'atlas_cells.csv',index=False);region=[]
for reg,g in f.groupby('region'):
 z=report(g);region.append({'region':reg,'cells':len(g),'diet_defined':z['diet_fraction_defined'],'diet_gamma_zero':z['diet_gamma_zero'],'all_inv_cells':z['all_inv_cells'],'coverage_mean':z['coverage_mean'],**{k+'_'+t:z[k+'_'+t]['cell'] for k in ['F','A','T','I'] for t in ['gamma','beta','fraction']},'block5':int(g[['row','col']].assign(row=g.row//5,col=g.col//5).drop_duplicates().shape[0])})
pd.DataFrame(region).to_csv(OUT/'regions.csv',index=False);sc=[]
for i,name in enumerate(scen):
 g,_,_=calc(common0,primary,i)
 if name=='P0_reference':assert g[[k+'_beta' for k in ['F','A','T','I']]].max().max()<1e-10
 sc.append({'scenario':name,**{k+'_fraction':avg(g[k+'_fraction']) for k in ['F','A','T','I']},**{k+'_rho_ref':rho(g[k+'_fraction'],f[k+'_fraction']) for k in ['F','A','T','I']}})
pd.DataFrame(sc).to_csv(OUT/'scenarios.csv',index=False)
rng=np.random.default_rng(20261204);ds,den=distance_set(common0);qq=q[ref][common0];mm=M[primary][:,common0]
for i in rng.choice(len(f),size=min(100,len(f)),replace=False):
 j=np.flatnonzero(mm[i]);p=qq[j]/len(j);w=p.sum(0);p/=w;g0=f.iloc[i]
 for k,(d,v) in ds.items():
  dd=d[np.ix_(j,j)];n=len(j);gamma=sum(dd[u,v]/n**2 for u in range(n) for v in range(n));alpha=sum(w[h]*sum(dd[u,v]*p[u,h]*p[v,h] for u in range(n) for v in range(n)) for h in range(16));close([gamma,alpha,gamma-alpha],[g0[k+'_gamma'],g0[k+'_alpha'],g0[k+'_beta']])
fields=['n_species','n_common','coverage','all_inv']+[k+'_'+c for k in ['F','A','T','I'] for c in ['gamma','alpha','beta','fraction']];mask=(f.row.to_numpy(),f.col.to_numpy())
with rasterio.open(OUT/'trophic_atlas.tif','w',driver='GTiff',height=int(r['shape'][0]),width=int(r['shape'][1]),count=len(fields),dtype='float32',crs='EPSG:6933',transform=Affine(*r['transform']),nodata=np.nan,compress='deflate') as dst:
 for i,c in enumerate(fields,1):
  ar=np.full(tuple(r['shape']),np.nan,dtype='float32');ar[mask]=f[c].to_numpy(dtype='float32');dst.write(ar,i);dst.set_band_description(i,c)
with rasterio.open(OUT/'trophic_atlas.tif') as d:
 assert d.crs.to_epsg()==6933
 for i,c in enumerate(fields,1):close(d.read(i)[mask],f[c].to_numpy(dtype='float32'),0)
receipt={'status':'MACRO_COMPLETE_SCENARIO_ONLY','protocol':'7adda2c6f03f64cce3ee1d47c125d1ee8ba4b977','input_hashes':PINS,'support':source_counts,'macro':summary,'regions':region,'scenarios':sc,'numeric_checks':checks,'max_error':maxerr,'limits':['EltonTraits semi-quantitative food categories; ABC includes uncertain/congeneric estimates.','D1/D2 excluded primary.','Identical diet profiles imply gamma zero and undefined ratio.','Fixed flight-trained q; no field validation or prey preference.']}
(OUT/'macro_receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n');print(json.dumps({'primary':summary['primary'],'regions':region,'scenarios':sc,'checks':checks,'max_error':maxerr},indent=2,allow_nan=False),flush=True)

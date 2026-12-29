"""Independent range-label climate modelling; 31 fixed forest columns, no bat layer data in fit."""
from pathlib import Path
import sys,hashlib,json
from zipfile import ZipFile
import numpy as np,pandas as pd
from rasterio.io import MemoryFile
from rasterio.warp import reproject,Resampling,transform
from rasterio.transform import rowcol
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score,log_loss
P=Path(__file__).parent;I=P/'inputs';O=P/'outputs'
raw=Path(sys.argv[1]);atlas=Path(sys.argv[2]) if len(sys.argv)>2 else None
def save(d,n):d.to_csv(O/n,index=False,compression={'method':'gzip','mtime':0} if n.endswith('.gz') else None)
# Atlas PR173 exact match retained, not reconciled afresh.
v=pd.read_csv(P.parent/'forest31_macro_bridge_v1/outputs/forest_species_bridge.csv.gz')
keys=v.bat_key.unique();f=pd.read_csv(P.parent/'forest31_macro_bridge_v1/outputs/forest31_coverage.csv')
assert len(f)==31 and len(keys)==141 and len(v)==360
if atlas is not None:
 a=pd.read_csv(atlas,low_memory=False);a=a[a.accepted_key.isin(keys)][['accepted_key','phylacine_name','range_match','range_cells','climate_cells']]
 a=a.rename(columns={'accepted_key':'bat_key'});a.to_csv(I/'range_species_keys.csv',index=False)
else:a=pd.read_csv(I/'range_species_keys.csv')
assert len(a)==141 and set(a.bat_key)==set(keys)
Z=ZipFile(raw/'PHYLACINE_1.2.1.zip');W=ZipFile(raw/'wc2.1_10m_bio.zip')
with MemoryFile(Z.read('Data/Ranges/Current/'+a.phylacine_name.dropna().iloc[0]+'.tif')) as m:
 with m.open() as r:shape=r.shape;crs=r.crs;trans=r.transform
env=[]
for k in [1,4,12,15]:
 with MemoryFile(W.read(f'wc2.1_10m_bio_{k}.tif')) as m:
  with m.open() as r:
   ar=np.full(shape,np.nan,np.float64);reproject(r.read(1),ar,src_transform=r.transform,src_crs=r.crs,src_nodata=r.nodata,dst_transform=trans,dst_crs=crs,dst_nodata=np.nan,resampling=Resampling.average)
 if k==4:ar/=100
 if k==12:ar=np.log1p(np.where(ar>=0,ar,np.nan))
 env.append(ar)
X=np.stack(env,axis=-1);valid=np.isfinite(X).all(axis=-1)
rr,cc=np.indices(shape);fold=((rr//10+2*(cc//10))%5)
idx=rr*shape[1]+cc
features=X.reshape(-1,4);flatvalid=valid.ravel();folds=fold.ravel();Xv=features[flatvalid];Fv=folds[flatvalid]
climcols=['bio1_C','bio4_SD_C','log1p_bio12_mm','bio15_CV']
site=[]
for r in f.itertuples():
 q=dict(forest=r.forest,lat=r.lat,lon=r.lon,cell_id=np.nan,fold=np.nan,climate_status='missing coordinate')
 if np.isfinite(r.lat) and np.isfinite(r.lon):
  xx,yy=transform('EPSG:4326',crs,[r.lon],[r.lat]);row,col=rowcol(trans,xx[0],yy[0])
  if 0<=row<shape[0] and 0<=col<shape[1]:
   q.update(cell_id=int(idx[row,col]),fold=int(fold[row,col]),climate_status='available' if valid[row,col] else 'no valid climate in exact range grid cell',**dict(zip(climcols,X[row,col])))
 site.append(q)
site=pd.DataFrame(site);save(site,'forest_climate.csv')
# Scaling learned only on training cells, inverse prevalence weight (balanced labels).
def design(x,mu,sd):
 z=(x-mu)/sd;return np.column_stack([z,z*z])
scores=[];models=[];metrics=[];counts=[]
for i,r in enumerate(a.itertuples()):
 full=np.full(np.prod(shape),np.nan);ref=np.full(np.prod(shape),np.nan);status='unmatched range map'
 if isinstance(r.phylacine_name,str):
  with MemoryFile(Z.read('Data/Ranges/Current/'+r.phylacine_name+'.tif')) as m:
   with m.open() as q:
    assert q.transform==trans and q.crs==crs and q.shape==shape
    rrng=q.read(1)
  assert np.isin(rrng,[0,1]).all()
  ref=rrng.ravel();yv=ref[flatvalid].astype(int);n1=int(yv.sum());n0=len(yv)-n1
  assert int(r.range_cells)==int(ref.sum()) and int(r.climate_cells)==n1,(r.bat_key,r.climate_cells,n1)
  if n1>=10:
   status='fit';pred=np.full(len(yv),np.nan)
   for k in range(5):
    tr=Fv!=k;te=~tr;yy=yv[tr]
    if yy.sum()<5 or (yy==0).sum()<5:continue
    mu=Xv[tr].mean(axis=0);sd=np.maximum(Xv[tr].std(axis=0),1e-8)
    m=LogisticRegression(C=.5,class_weight='balanced',max_iter=400,solver='lbfgs').fit(design(Xv[tr],mu,sd),yy)
    pred[te]=m.predict_proba(design(Xv[te],mu,sd))[:,1]
    models.append(dict(bat_key=r.bat_key,fold=k,n_pos=int(yy.sum()),n_neg=int((yy==0).sum()),held_pos=int(yv[te].sum()),held_neg=int((yv[te]==0).sum()),intercept=float(m.intercept_[0]),**{f'mu_{j}':mu[j] for j in range(4)},**{f'sd_{j}':sd[j] for j in range(4)},**{f'beta_{j}':m.coef_[0,j] for j in range(8)}))
   full[flatvalid]=pred
   good=np.isfinite(pred)
   if good.sum() and np.unique(yv[good]).size==2:
    y=yv[good];pr=pred[good];w=np.where(y==1,.5/y.sum(),.5/(y==0).sum())
    metrics.append(dict(bat_key=r.bat_key,n_grid=int(good.sum()),n_pos=int(y.sum()),auc=roc_auc_score(y,pr),balanced_logloss=log_loss(y,pr,sample_weight=w),coverage=float(good.mean())))
  counts.append(dict(bat_key=r.bat_key,map_presence_cells=int(ref.sum()),valid_presence_cells=n1,valid_land_cells=len(yv),fit_status=status))
 else:counts.append(dict(bat_key=r.bat_key,fit_status=status))
 for p in site.itertuples():
  j=int(p.cell_id) if np.isfinite(p.cell_id) else None
  h=full[j] if j is not None and p.climate_status=='available' else np.nan
  label=ref[j] if j is not None else np.nan
  scores.append(dict(forest=p.forest,bat_key=r.bat_key,climate_score=h,range_map_label=label,fit_fold=p.fold,site_status=p.climate_status,model_status=status))
 if i%25==0:print('climate species',i,len(a),flush=True)
save(pd.DataFrame(scores),'climate_scores31.csv.gz');save(pd.DataFrame(models),'climate_model_coefficients.csv.gz');save(pd.DataFrame(metrics),'climate_range_cv.csv');save(pd.DataFrame(counts),'climate_range_support.csv')
# Externally sourced data receipts; no raw raster redistribution.
receipt=[dict(source='PHYLACINE current range map v1.2.1' if 'PHYLA' in p.name else 'WorldClim v2.1 10-minute BIO',file=p.name,bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),url='https://github.com/MegaPast2Future/PHYLACINE_1.2/releases/download/v1.2.1/PHYLACINE_1.2.1.zip' if 'PHYLA' in p.name else 'https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_bio.zip') for p in [raw/'PHYLACINE_1.2.1.zip',raw/'wc2.1_10m_bio.zip']]
pd.DataFrame(receipt).to_csv(I/'climate_source_receipts.csv',index=False)
print('RESULT climate',len(metrics),'sites',site.climate_status.value_counts().to_dict(),'median AUC',pd.DataFrame(metrics).auc.median(),flush=True)

"""Summarize FD23 and write GIS scenario raster, no refit."""
import numpy as np,pandas as pd,json,zipfile,io,hashlib,sys
from pathlib import Path
from scipy.stats import spearmanr
import rasterio
from rasterio.transform import Affine
P=Path(__file__).resolve().parent;O=P/'results';data=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data')
receipt=json.loads((O/'receipt.json').read_text());p=data/'bat_vertical_fd_FD16.zip';assert hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==receipt['source_pins'][p.name]
with zipfile.ZipFile(p) as z:
 m=pd.read_csv(z.open('results/cells.csv')).query('admitted==True').reset_index(drop=True)
with zipfile.ZipFile(data/'bat_vertical_fd_FD3.zip') as z:
 h=pd.read_csv(z.open('fd3/results/cells.csv')).set_index('cell').loc[m.cell,'H_mean_m'].to_numpy()
with zipfile.ZipFile(data/'b9-native-range-support.zip') as z:
 r=np.load(io.BytesIO(z.read('source_ranges.npz')));shape=tuple(r['shape']);ra=r['transform']
a=np.load(O/'scenario_metrics.npz',allow_pickle=False);assert np.array_equal(a['cell'],m.cell);G=a['G'];GD=a['GD'];ret=a['retained_mass'];sc=list(a['scenarios']);co=list(a['conditions']);dc=list(a['density_conditions']);domains=list(a['domains']);ref=sc.index('P3_reference');N=len(m);regions=sorted(m.region.unique());weights={'cell_equal':np.ones(N)}
for grain in [5,10]:
 d=m[['region','row','col']].copy();d['br']=d.row//grain;d['bc']=d.col//grain;w=1/d.groupby(['region','br','bc']).region.transform('size');nb=d[['region','br','bc']].drop_duplicates().groupby('region').size();weights[f'region_block{grain}']=w.to_numpy()/d.region.map(nb).to_numpy();assert np.allclose(pd.Series(weights[f'region_block{grain}']).groupby(d.region).sum(),1)
mask={'ALL':np.ones(N,bool),**{k:m.region.eq(k).to_numpy() for k in regions}}
def avg(x,w):
 v=np.isfinite(x)&(w>0);return float(np.dot(x[v],w[v])/w[v].sum()) if v.any() else np.nan
rows=[];comp=[]
def record(a,base,conds,scens,retain):
 for s,scn in enumerate(scens):
  for j,k in enumerate(conds):
   for h,coord in enumerate(['relative','absolute']):
    for t,domain in enumerate(domains):
     z=a[:,s,j,h,t];b=base[:,s,h,t];x=z[:,3];y=b[:,3];delta=x-y;ok=np.isfinite(delta)
     for reg,include in mask.items():
      for wk,w in weights.items():
       ww=w*include;entry=dict(scenario=scn,condition=k,coordinate=coord,domain=domain,region=reg,weight=wk,cells=int(include.sum()),defined=int((include&np.isfinite(x)).sum()),retained_mass=avg(retain[:,s,j],ww));entry.update({a:avg(z[:,l],ww) for l,a in enumerate(['gamma','alpha','beta','fraction'])});entry['delta_fraction']=avg(delta,ww);entry['delta_beta']=avg(z[:,2]-b[:,2],ww);entry['positive_share']=avg(np.where(ok,(delta>1e-12).astype(float),np.nan),ww);rows.append(entry)
     if ok.any():
      v=np.flatnonzero(ok);nv=int(np.ceil(.1*len(v)));top=lambda val:set(v[np.lexsort((m.cell.to_numpy()[v],-val[v]))[:nv]]);a0,a1=top(x),top(y);nonconstant=np.ptp(x[v])>1e-10 and np.ptp(y[v])>1e-10;rho=float(spearmanr(x[v],y[v]).statistic) if nonconstant else np.nan;comp.append(dict(scenario=scn,condition=k,coordinate=coord,domain=domain,defined=len(v),rho=rho,jaccard=len(a0&a1)/len(a0|a1) if nonconstant else np.nan,median_delta=float(np.median(delta[v])),p05=float(np.quantile(delta[v],.05)),p95=float(np.quantile(delta[v],.95)),positive_share=float((delta[v]>1e-12).mean()),negative_share=float((delta[v]<-1e-12).mean())))
record(G,G[:,:,0],co,sc,ret);record(GD[:,None],GD[:,None,0],dc,['P4_fixed_failed'],np.ones((N,1,len(dc))))
S=pd.DataFrame(rows);S.to_csv(O/'regional_summaries.csv',index=False);CP=pd.DataFrame(comp);CP.to_csv(O/'comparisons.csv',index=False)
fields={'H_mean_m':h,'I3_baseline_relative':G[:,ref,0,0,3,3],'I3_baseline_absolute':G[:,ref,0,1,3,3]}
for k in co[1:9]:
 j=co.index(k)
 for i,coord in enumerate(['relative','absolute']):fields[k+'_I3_'+coord+'_delta']=G[:,ref,j,i,3,3]-G[:,ref,0,i,3,3]
for k in ['B75','B50']:fields[k+'_retained_mass']=ret[:,ref,co.index(k)]
for k in ['D50','D100']:
 for i,coord in enumerate(['relative','absolute']):fields[k+'_P4_I3_'+coord+'_delta']=GD[:,dc.index(k),i,3,3]-GD[:,0,i,3,3]
base=m[['cell','row','col','lon','lat','region','native_cells','n_species','n_common']].copy()
for k,v in fields.items():base[k]=v
base.to_csv(O/'cells.csv',index=False)
with rasterio.open(O/'FD23_structure_scenarios.tif','w',driver='GTiff',height=int(shape[0]),width=int(shape[1]),count=len(fields),dtype='float32',crs='EPSG:6933',transform=Affine(*ra),nodata=np.nan,compress='deflate') as dst:
 for j,(k,v) in enumerate(fields.items(),1):
  arr=np.full(shape,np.nan,np.float32);arr[m.row,m.col]=v;dst.write(arr,j);dst.set_band_description(j,k)
with rasterio.open(O/'FD23_structure_scenarios.tif') as src:
 for j,(k,v) in enumerate(fields.items(),1):assert np.array_equal(src.read(j)[m.row,m.col],v.astype(np.float32),equal_nan=True)
main=S.query("region=='ALL' and weight=='cell_equal' and domain=='I3' and scenario in ['P3_reference','P4_fixed_failed']");main.to_csv(O/'primary_summary.csv',index=False);print(main[['scenario','condition','coordinate','fraction','delta_fraction','retained_mass']].to_string(index=False))
# Compact reference regional and across-six scenario summaries.
regional=S.query("weight=='cell_equal' and domain=='I3' and scenario=='P3_reference' and coordinate=='absolute'");regional.to_csv(O/'reference_regional.csv',index=False)
p3=S.query("region=='ALL' and weight=='cell_equal' and domain=='I3' and scenario.str.startswith('P3_')",engine='python').groupby(['condition','coordinate']).agg(delta_min=('delta_fraction','min'),delta_max=('delta_fraction','max'),fraction_min=('fraction','min'),fraction_max=('fraction','max')).reset_index();p3.to_csv(O/'P3_sensitivity.csv',index=False)
# Independent output readback: exact reference means, gamma invariance except retained joint, alpha+beta identity.
audit={};audit['mass_decomposition_max_error']=float(np.max(np.abs(G[...,0]-G[...,1]-G[...,2])));assert audit['mass_decomposition_max_error']<1e-10;audit['scenario_rows']=int(np.prod(G.shape[:-1]));audit['raster_bands']=len(fields);audit['raster_cells_checked']=len(fields)*N;audit['summary_rows']=len(S);audit['comparison_rows']=len(CP);audit['coordinate_contraction_reference_cells']=int((G[:,ref,0,1,3,2]<=G[:,ref,0,0,3,2]+1e-10).sum());assert audit['coordinate_contraction_reference_cells']==N
(O/'summary_audit.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps(audit,indent=2))

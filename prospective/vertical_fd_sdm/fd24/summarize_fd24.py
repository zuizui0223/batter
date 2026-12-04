"""FD24 independent output aggregation and annual-support replay; no fitting."""
import numpy as np,pandas as pd,json,zipfile,io,hashlib,sys,math
from pathlib import Path
from scipy.stats import spearmanr
import rasterio
from rasterio.transform import Affine
P=Path(__file__).resolve().parent;O=P/'results';data=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data')
receipt=json.loads((O/'receipt.json').read_text())
def pin(n):
 p=data/n;assert hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==receipt['source_pins'][n];return zipfile.ZipFile(p)
with pin('bat_vertical_fd_FD16.zip') as z:m=pd.read_csv(z.open('results/cells.csv')).query('admitted==True').reset_index(drop=True)
with pin('b9-native-range-support.zip') as z:
 a=np.load(io.BytesIO(z.read('source_ranges.npz')),allow_pickle=False);shape=tuple(a['shape']);ra=a['transform']
with pin('fd24-annual-gedi-native.zip') as z:
 b=z.read('annual_native.npz');assert hashlib.sha256(b).hexdigest()==receipt['source_receipt']['native_sha256'];a=np.load(io.BytesIO(b),allow_pickle=False);v={k:a[k] for k in a.files}
er=v['transform'];xx=er[2]+(v['col']+.5)*er[0];yy=er[5]+(v['row']+.5)*er[4];keys=np.floor((yy-ra[5])/ra[4]).astype(int)*shape[1]+np.floor((xx-ra[2])/ra[0]).astype(int);orig=np.isin(keys,m.cell);assert orig.sum()==134003
settings=[('primary',100,.5,'mean','raw',False),('count10',10,.5,'mean','raw',False),('count50',50,.5,'mean','raw',False),('count500',500,.5,'mean','raw',False),('coverage75',100,.75,'mean','raw',False),('median',100,.5,'median','raw',False),('screen2m',100,.5,'mean','2m',False),('screenSE',100,.5,'mean','SE',False),('all3years',100,.5,'mean','raw',True),('no_count_threshold',0,.5,'mean','raw',False)]
rows=[];comp=[];supports=[];annual=[];audit={'settings':len(settings),'scenario_rows':0,'support_cells_checked':0,'max_decomposition_error':0.,'max_csv_replay_error':0.,'max_support_error':0.,'max_relative_A_change':0.,'max_P0_beta':0.}
def valid(h,year,ct,base):
 x=v[f'{h}_{year}'];s=v[f'se_{year}'];n=v[f'count_{year}'];return np.isfinite(x)&(x>0)&(x<=80)&np.isfinite(s)&(s>=0)&np.isfinite(n)&(n>=ct)&((x>=5) if base else True)
def avg(x,w):
 k=np.isfinite(x)&(w>0);return float(x[k]@w[k]/w[k].sum()) if k.any() else np.nan
for year in (2020,2021,2022):
 h=v[f'mean_{year}'];n=v[f'count_{year}'];s=v[f'se_{year}'];annual.append(dict(year=year,native_total=int(orig.sum()),height_nan=int((orig&~np.isfinite(h)).sum()),height_zero=int((orig&(h==0)).sum()),height_negative=int((orig&(h<0)).sum()),height_gt80=int((orig&(h>80)).sum()),height_positive_le80=int((orig&np.isfinite(h)&(h>0)&(h<=80)).sum()),count_missing=int((orig&~np.isfinite(n)).sum()),count_below100=int((orig&np.isfinite(n)&(n<100)).sum()),se_invalid=int((orig&(~np.isfinite(s)|(s<0))).sum()),eligible=int((orig&valid('mean',year,100,year==2020)).sum())))
for label,ct,cov,ht,screen,three in settings:
 sup=json.loads((O/f'support_{label}.json').read_text());supports.append(sup);f=pd.read_csv(O/f'cells_{label}.csv');a=np.load(O/f'metrics_{label}.npz',allow_pickle=False);G=a['G'];ret=a['retained_mass'];assert np.array_equal(a['cell'],f.cell);assert len(f)==sup['coarse_cells']
 sc=list(a['scenarios']);conds=list(a['conditions']);coords=list(a['coordinate']);domains=list(a['domains']);metrics=list(a['metrics']);ref=sc.index('P3_reference');N=len(f);assert G.shape==(N,8,5,2,4,4)
 mask=valid(ht,2020,ct,True)&valid(ht,2022,ct,False)&orig
 if three:mask &= valid(ht,2021,ct,False)
 assert mask.sum()==sup['matched_native_all'];natives=pd.DataFrame({'cell':keys[mask],'H20':v[f'{ht}_2020'][mask],'H22':v[f'{ht}_2022'][mask]})
 h0=natives.H20.to_numpy();h1=natives.H22.to_numpy();d=h1-h0
 if screen=='2m':k=abs(d)<2
 elif screen=='SE':k=abs(d)<=2*np.sqrt(v['se_2020'][mask]**2+v['se_2022'][mask]**2)
 else:k=np.zeros(len(d),bool)
 natives['H22_scenario']=np.where(k,h0,h1);natives['decline']=(d<0);natives['screened']=k;natives['delta']=d
 nn=natives.groupby('cell').agg(paired_native=('H20','size'),H20=('H20','mean'),H22=('H22','mean'),H22_scenario=('H22_scenario','mean'),delta=('delta','mean'),native_decline=('decline','mean'),native_screened_fraction=('screened','mean')).reindex(m.cell);ok=(nn.paired_native>=5)&(nn.paired_native.to_numpy()/m.native_cells.to_numpy()>=cov);assert np.array_equal(m.cell.to_numpy()[ok],f.cell)
 # screen flag counts zero changes as screened in the predicate; stored changed share excludes exactly equal heights.
 for c in ['paired_native','H20','H22','H22_scenario','delta','native_decline']:
  e=float(np.max(abs(nn.loc[f.cell,c].to_numpy()-f[c].to_numpy())));assert e<1e-9; audit['max_support_error']=max(audit['max_support_error'],e)
 assert int(f.paired_native.sum())==sup['native_used'];audit['support_cells_checked']+=N*6
 # verify all saved reference absolute CSV fields against NPZ
 for j,k in enumerate(conds):
  for t,domain in enumerate(domains):
   for l,metric in enumerate(metrics):
    x=f[f'{k}_{domain}_{metric}'].to_numpy();y=G[:,ref,j,1,t,l];assert np.array_equal(np.isnan(x),np.isnan(y));good=np.isfinite(x);e=float(np.max(abs(x[good]-y[good]))) if good.any() else 0.;assert e<1e-10;audit['max_csv_replay_error']=max(audit['max_csv_replay_error'],e)
 e=float(np.max(abs(G[...,0]-G[...,1]-G[...,2])));assert e<1e-10;audit['max_decomposition_error']=max(audit['max_decomposition_error'],e)
 e=float(np.max(abs(G[:,:,1,0,:,:3]-G[:,:,0,0,:,:3])));assert e<1e-10;audit['max_relative_A_change']=max(audit['max_relative_A_change'],e)
 e=float(np.max(G[:,sc.index('P0_reference'),:,:,:,2]));assert e<1e-10;audit['max_P0_beta']=max(audit['max_P0_beta'],e);audit['scenario_rows']+=int(np.prod(G.shape[:-1]));assert np.all((ret>0)&(ret<=1+1e-10))
 weights={'cell_equal':np.ones(N)}
 for grain in (5,10):
  df=f[['region','row','col']].copy();df['br']=df.row//grain;df['bc']=df.col//grain;w=1/df.groupby(['region','br','bc']).region.transform('size');nb=df[['region','br','bc']].drop_duplicates().groupby('region').size();weights[f'region_block{grain}']=w.to_numpy()/df.region.map(nb).to_numpy();assert np.allclose(pd.Series(weights[f'region_block{grain}']).groupby(df.region).sum(),1)
 regionmask={'ALL':np.ones(N,bool),**{k:f.region.eq(k).to_numpy() for k in sorted(f.region.unique())}}
 for s,scn in enumerate(sc):
  for j,k in enumerate(conds):
   for h,coord in enumerate(coords):
    for t,domain in enumerate(domains):
     z=G[:,s,j,h,t];b=G[:,s,0,h,t];x=z[:,3];y=b[:,3];delta=x-y;good=np.isfinite(delta)
     for reg,include in regionmask.items():
      for wk,w in weights.items():
       ww=w*include;entry=dict(setting=label,scenario=scn,condition=k,coordinate=coord,domain=domain,region=reg,weight=wk,cells=int(include.sum()),defined=int((include&np.isfinite(x)).sum()),retained_mass=avg(ret[:,s],ww) if k in ('B22','B_eq22') else 1.0);entry.update({metric:avg(z[:,l],ww) for l,metric in enumerate(metrics)});entry['delta_fraction']=avg(delta,ww);entry['delta_beta']=avg(z[:,2]-b[:,2],ww);entry['relative_change_percent']=100*entry['delta_fraction']/avg(y,ww) if avg(y,ww)>1e-10 else np.nan;entry['positive_share']=avg(np.where(good,(delta>1e-10).astype(float),np.nan),ww);entry['negative_share']=avg(np.where(good,(delta< -1e-10).astype(float),np.nan),ww);rows.append(entry)
     if good.any():
      ii=np.flatnonzero(good);nv=int(np.ceil(.1*len(ii)));top=lambda v:set(ii[np.lexsort((f.cell.to_numpy()[ii],-v[ii]))[:nv]]);aa,bb=top(x),top(y);nonconstant=np.ptp(x[ii])>1e-10 and np.ptp(y[ii])>1e-10;comp.append(dict(setting=label,scenario=scn,condition=k,coordinate=coord,domain=domain,defined=len(ii),rho=float(spearmanr(x[ii],y[ii]).statistic) if nonconstant else np.nan,jaccard=len(aa&bb)/len(aa|bb) if nonconstant else np.nan,median_delta=float(np.median(delta[ii])),p05=float(np.quantile(delta[ii],.05)),p95=float(np.quantile(delta[ii],.95)),positive_share=float((delta[ii]>1e-10).mean()),negative_share=float((delta[ii]<-1e-10).mean())))
 if label=='primary':
  fields={k:f[k].to_numpy() for k in ['H20','H22','delta','paired_native','native_coverage','native_decline','matched21','three_year_monotone','mean_median_delta_disagree','direct_archive_share','inside_hull_share','n_common']};fields['I3_baseline_absolute']=G[:,ref,0,1,3,3];fields['I3_baseline_relative']=G[:,ref,0,0,3,3]
  for j,k in enumerate(conds[1:],1):
   for h,coord in enumerate(coords):fields[k+'_I3_'+coord+'_delta']=G[:,ref,j,h,3,3]-G[:,ref,0,h,3,3]
  fields['B22_retained_mass']=ret[:,ref];fields['B_eq22_I3_absolute_delta_P3_spread']=np.ptp(G[:,2:,3,1,3,3]-G[:,2:,0,1,3,3],axis=1)
  with rasterio.open(O/'FD24_annual_GEDI_scenarios.tif','w',driver='GTiff',height=int(shape[0]),width=int(shape[1]),count=len(fields),dtype='float32',crs='EPSG:6933',transform=Affine(*ra),nodata=np.nan,compress='deflate') as dst:
   for j,(k,vv) in enumerate(fields.items(),1):
    arr=np.full(shape,np.nan,np.float32);arr[f.row,f.col]=vv;dst.write(arr,j);dst.set_band_description(j,k)
  with rasterio.open(O/'FD24_annual_GEDI_scenarios.tif') as src:
   for j,(k,vv) in enumerate(fields.items(),1):assert np.array_equal(src.read(j)[f.row,f.col],vv.astype(np.float32),equal_nan=True)
  audit['raster_bands']=len(fields);audit['raster_cells_checked']=len(fields)*N
  primary_geo=f.copy();primary_geo['retained_mass']=ret[:,ref];primary_geo.to_csv(O/'primary_cells.csv',index=False)
  receipt['primary']={**sup,'native_weighted_H20':float(np.average(f.H20,weights=f.paired_native)),'native_weighted_H22':float(np.average(f.H22,weights=f.paired_native)),'direct_archive_share_mean':float(f.direct_archive_share.mean()),'inside_hull_share_mean':float(f.inside_hull_share.mean()),'common_taxa_mean':float(f.n_common.mean()),'n_common_min':int(f.n_common.min()),'n_common_max':int(f.n_common.max())}
  for reg,include in regionmask.items():
   ff=f.loc[include];annual.append(dict(year='2020-22',region=reg,cells=len(ff),paired_native=int(ff.paired_native.sum()),H20=ff.H20.mean(),H22=ff.H22.mean(),delta=ff.delta.mean(),H20_native_weighted=np.average(ff.H20,weights=ff.paired_native),H22_native_weighted=np.average(ff.H22,weights=ff.paired_native),native_coverage=ff.native_coverage.mean(),matched21=int(ff.matched21.sum()),three_year_monotone=ff.three_year_monotone.mean(),direct_archive_share=ff.direct_archive_share.mean(),inside_hull_share=ff.inside_hull_share.mean(),shot_ratio=ff.shot_ratio.mean()))
 print(label,N,flush=True)
S=pd.DataFrame(rows);S.to_csv(O/'regional_summaries.csv',index=False);CP=pd.DataFrame(comp);CP.to_csv(O/'comparisons.csv',index=False);pd.DataFrame(supports).to_csv(O/'support_sensitivity.csv',index=False);pd.DataFrame(annual).to_csv(O/'annual_support.csv',index=False)
main=S.query("region=='ALL' and weight=='cell_equal' and domain=='I3' and scenario=='P3_reference'");main.to_csv(O/'primary_summary.csv',index=False)
regional=S.query("setting=='primary' and weight=='cell_equal' and domain=='I3' and scenario=='P3_reference' and coordinate=='absolute'");regional.to_csv(O/'reference_regional.csv',index=False)
p3=S.query("region=='ALL' and weight=='cell_equal' and domain=='I3' and coordinate=='absolute' and scenario.str.startswith('P3_')",engine='python').groupby(['setting','condition']).agg(delta_min=('delta_fraction','min'),delta_max=('delta_fraction','max'),relative_change_min=('relative_change_percent','min'),relative_change_max=('relative_change_percent','max'),fraction_min=('fraction','min'),fraction_max=('fraction','max')).reset_index();p3.to_csv(O/'P3_sensitivity.csv',index=False)
audit['summary_rows']=len(S);audit['comparison_rows']=len(CP);audit['numeric_checks_source_replays_and_integration']=int(receipt['input_checks']+sum(x['numeric_checks'] for x in supports));audit['independent_direct_checks_included']=int(sum(x['direct_checks'] for x in supports));audit['max_integration_error']=max(x['max_error'] for x in supports);(O/'summary_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
receipt['status']='COMPLETE_CONDITIONAL_ANNUAL_HEIGHT_SCENARIOS_NO_ECOLOGICAL_CALIBRATION';receipt['audit']=audit;receipt['settings']=[x['setting'] for x in supports];(O/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n');print(main.query("coordinate=='absolute'")[["setting","condition","cells","fraction","relative_change_percent"]].to_string(index=False));print(json.dumps(audit,indent=2))

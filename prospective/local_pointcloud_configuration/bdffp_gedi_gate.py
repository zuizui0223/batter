"""Public actual GEDI V3 shot-level spatial and temporal support screen.
No biological outcome fit. Candidate coordinate crosswalk remains unverified."""
import hashlib, importlib.metadata, json, pathlib, sys
import numpy as np
import pandas as pd
import geopandas as gpd
from shapely.geometry import box
from pyproj import Transformer
import gedidb as gdb
HERE=pathlib.Path(__file__).resolve().parent
OUT=HERE/'gedi_gate_output';OUT.mkdir(exist_ok=True)
START='2019-04-17';END='2023-03-16'
UPSTREAM='cb42331f86fd64e4e9d4b9e5ecac7abadb6c2cd9'
FIELDS=['pavd_z','rh:98','pai','cover','dz','l2a_quality_flag_rel3','l2b_quality_flag_rel3','degrade_flag','sensitivity']
report={'status':'START','date_range':[START,END],'source':'GFZ public GEDI L2-L4 V003','upstream_commit':UPSTREAM,'fields':FIELDS,'locations':{},'limits':['Spatial and approximate temporal support only; coordinate mapping, survey dates, canopy detector location, actual effort and disturbance not verified.','V3 waveform derived shot profiles, not discrete point clouds.','Orbit-beam keys are observation passes, not proof of distinct independent transects.','No primary ecological support from this screen alone.','Possible date match uses latest plausible survey date; guaranteed date match uses earliest. 2013 dry and 2014 wet bracketed conservatively; no primary admission without campaign dates.']}
def save():
    (OUT/'receipt.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print('BDFFP_GEDI_GATE '+json.dumps(report,allow_nan=False),flush=True)
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
sites=pd.read_csv(HERE/'yoh_thesis_coordinates_candidate.csv')
assert len(sites)==160 and sites.thesis_point.is_unique
keys=pd.read_csv('prior/candidate_key_join.csv')
matched=set(keys.loc[keys['_merge'].eq('both'),'thesis_point'].dropna())
assert len(matched)==71 and len(keys)==72
sites['clean_key_candidate']=sites.thesis_point.isin(matched)
report['site_input_sha256']=sha(HERE/'yoh_thesis_coordinates_candidate.csv')
report['candidate_crosswalk_sha256']=sha(pathlib.Path('prior/candidate_key_join.csv'))
P=Transformer.from_crs(4326,32720,always_xy=True);I=Transformer.from_crs(32720,4326,always_xy=True)
sites['x'],sites['y']=P.transform(sites.lon.to_numpy(),sites.lat.to_numpy())
def min_date_mask(t,days):
    return t.le(pd.Timestamp(days,tz='UTC'))
# Dry season 2013; 2014 wet date uncertainty retained from source archive.
# For <=5y only upper temporal bound possible for 2014; dry season has zero possible.
WINDOWS={
'all_2019_2023':None,
'dry2013_5y_possible':'2018-10-31',
'dry2013_5y_guaranteed':'2018-07-01',
'wet2014_5y_possible':'2019-11-01',
'wet2014_5y_guaranteed':'2019-01-01',
'dry2013_10y_possible':'2023-10-31',
'dry2013_10y_guaranteed':'2023-07-01',
'wet2014_10y_possible':'2024-11-01',
'wet2014_10y_guaranteed':'2024-01-01'}
def quant(x,p):
    return float(np.quantile(x,p)) if len(x) else None
def main():
    d=importlib.metadata.distribution('gedidb').read_text('direct_url.json')
    assert json.loads(d)['vcs_info']['commit_id']==UPSTREAM
    report['software']={k:importlib.metadata.version(k) for k in ('gedidb','tiledb','numpy','pandas','pyproj','geopandas')}
    provider=gdb.GEDIProvider(storage_type='s3',s3_bucket='dog-ext--gedidb--gedi-l2-l4-v003',url='https://s3.gfz.de',config_overrides={'vfs.s3.no_sign_request':'true','vfs.s3.connect_timeout_ms':'15000','vfs.s3.request_timeout_ms':'90000','vfs.s3.max_parallel_ops':'4','sm.compute_concurrency_level':'4','sm.io_concurrency_level':'4','py.init_buffer_bytes':'1048576'})
    ledger=[];shot_ledgers=[];all_shots=set()
    try:
        meta=provider.get_available_variables()
        need={v.split(':')[0] for v in FIELDS}
        assert need.issubset(set(meta.index))
        labels=[int(float(x)) for x in meta.loc['pavd_z','profile_labels'].split(',')]
        rhlabels=[int(float(x)) for x in meta.loc['rh','profile_labels'].split(',')]
        assert labels==list(range(0,150,5)) and 98 in rhlabels
        report['pavd_labels_m']=labels
        report['status']='SCHEMA_READY';save()
        for loc,g in sites.groupby('location',sort=True):
            rec={'status':'QUERY_START','n_candidate_sites':len(g),'n_clean_key_candidates':int(g.clean_key_candidate.sum())}
            report['locations'][loc]=rec;save()
            # UTM rectangle enclosing every frozen 500 m circle; convert all corners.
            xmin,xmax=g.x.min()-510,g.x.max()+510;ymin,ymax=g.y.min()-510,g.y.max()+510
            lon,lat=I.transform([xmin,xmin,xmax,xmax],[ymin,ymax,ymin,ymax])
            bounds=[min(lon),min(lat),max(lon),max(lat)]
            rec['query_bounds']=bounds
            roi=gpd.GeoDataFrame(geometry=[box(*bounds)],crs='EPSG:4326')
            data=provider.get_data(variables=FIELDS,geometry=roi,start_time=START,end_time=END,query_type='bounding_box',return_type='dataframe')
            if data is None or not len(data):
                rec.update(status='NO_RETURNED_SHOTS',returned_shots=0)
                data=pd.DataFrame(columns=['latitude','longitude','time','shot_number','pavd_z','rh_p98',*FIELDS[2:]])
            required={'latitude','longitude','time','shot_number','pavd_z','rh_p98',*FIELDS[2:]}
            assert required.issubset(data.columns)
            assert len(data)<=100000
            rec['returned_shots']=len(data)
            t=pd.to_datetime(data.time,errors='coerce',utc=True)
            good_date=t.ge(pd.Timestamp(START,tz='UTC'))&t.lt(pd.Timestamp(END,tz='UTC')+pd.Timedelta(days=1))
            valid=(data.longitude.between(bounds[0],bounds[2])&data.latitude.between(bounds[1],bounds[3])&good_date)
            data=data.loc[valid].copy().reset_index(drop=True)
            rec['in_bounds_time_rows']=len(data)
            assert data.shot_number.notna().all() and not data.shot_number.duplicated().any()
            # Shot identifiers must be integer-valued, not lossy float representations.
            assert not pd.api.types.is_float_dtype(data.shot_number) or len(data)==0
            ids=data.shot_number.map(lambda x:str(int(x)).zfill(18))
            assert ids.str.fullmatch(r'\d{18}').all()
            assert not all_shots.intersection(ids)
            all_shots.update(ids)
            data['shot_id']=ids;data['orbit_beam']=ids.str[:7]
            t=pd.to_datetime(data.time,errors='coerce',utc=True)
            xx,yy=P.transform(data.longitude.to_numpy(float),data.latitude.to_numpy(float))
            prof=np.asarray(data.pavd_z.tolist(),dtype=float).reshape(len(data),30)
            q=(data.l2a_quality_flag_rel3.eq(1)&data.l2b_quality_flag_rel3.eq(1)&data.degrade_flag.eq(0)&data.sensitivity.between(.9,1)).to_numpy(bool)
            pai=pd.to_numeric(data.pai,errors='coerce').to_numpy(float)
            rh=pd.to_numeric(data.rh_p98,errors='coerce').to_numpy(float)
            cover=pd.to_numeric(data.cover,errors='coerce').to_numpy(float)
            dz=pd.to_numeric(data.dz,errors='coerce').to_numpy(float)
            physical=np.isfinite(pai)&(pai>=0)&np.isfinite(rh)&(rh>=0)&(rh<=150)&np.isfinite(cover)&(cover>=0)&(cover<=100)&np.isclose(dz,5)
            use=q&np.isfinite(prof).all(1)&(prof>=0).all(1)&physical
            rec['valid_profile_shots']=int(use.sum())
            data['quality_admitted']=use
            data['sensitivity_95']=data.sensitivity.ge(.95)
            data['time']=t.astype(str)
            save_shots=data[['shot_id','orbit_beam','latitude','longitude','time','rh_p98','pai','cover','sensitivity','quality_admitted','sensitivity_95']].copy()
            for i,l in enumerate(labels):save_shots['pavd_label_'+str(l)]=prof[:,i]
            save_shots['location']=loc
            shot_ledgers.append(save_shots)
            for s in g.itertuples():
                ds=np.hypot(xx-s.x,yy-s.y)
                for radius in (100,250,500):
                    near=ds<=radius
                    for win,cut in WINDOWS.items():
                        tm=np.ones(len(data),dtype=bool) if cut is None else min_date_mask(t,cut).to_numpy(bool)
                        for sens in (.9,.95):
                            m=near&tm&use&data.sensitivity.ge(sens).to_numpy(bool)
                            valid_ids=data.loc[m,'orbit_beam']
                            n=int(m.sum());passes=int(valid_ids.nunique())
                            ledger.append({'point':s.thesis_point,'location':loc,'transect':s.transect,'signed_distance_candidate':int(s.proposed_signed_edge_m),'clean_key_candidate':bool(s.clean_key_candidate),'radius_m':radius,'window':win,'min_sensitivity':sens,'n_raw':int((near&tm).sum()),'n_quality':n,'n_orbit_beam_passes':passes,'screen_n10_2passes':n>=10 and passes>=2,'nearest_quality_m':float(ds[m].min()) if n else None,'rh98_m_median':quant(rh[m],.5),'mean_pavd_first_label':float(prof[m,0].mean()) if n else None,'mean_pai':float(pai[m].mean()) if n else None})
            rec['status']='SCREEN_COMPLETE';save()
    finally:
        provider.close()
    df=pd.DataFrame(ledger);df.to_csv(OUT/'site_support.csv',index=False)
    p=pd.concat(shot_ledgers,ignore_index=True);p.to_csv(OUT/'shots.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    report['shot_output_sha256']=sha(OUT/'shots.csv.gz')
    report['site_output_sha256']=sha(OUT/'site_support.csv')
    summary=[]
    for (rad,win,sens),q in df.groupby(['radius_m','window','min_sensitivity'],sort=True):
        for scope,z in [('all160',q),('clean71',q[q.clean_key_candidate])]:
            summary.append({'radius_m':int(rad),'window':win,'min_sensitivity':float(sens),'scope':scope,'n_sites':len(z),'any_quality':int(z.n_quality.gt(0).sum()),'n10':int(z.n_quality.ge(10).sum()),'n10_2passes':int(z.screen_n10_2passes.sum()),'locations_pass':int(z.loc[z.screen_n10_2passes,'location'].nunique()),'transects_pass':int(z.loc[z.screen_n10_2passes,'transect'].nunique()),'max_shots':int(z.n_quality.max())})
    report['summary']=summary
    report['status']='SPATIAL_TEMPORAL_SCREEN_COMPLETE';save()
try: main()
except Exception as e:
    report.update(status='SOURCE_OR_SCHEMA_STOP',error_type=type(e).__name__,error=str(e)[:300]);save();raise

"""Process bounded real LAZ tiles around two published locality candidates (not towers).
Return-height and observed-return metrics only; no inferred free-space/occupancy."""
from pathlib import Path
import hashlib, json, math, re
import numpy as np
import pandas as pd
import requests
import laspy
from scipy.spatial import cKDTree
from scipy.interpolate import LinearNDInterpolator
from shapely.geometry import box,Point
from pyproj import Transformer,CRS
HERE=Path(__file__).resolve().parent
OUT=HERE/'nouragues_points_output';OUT.mkdir(exist_ok=True)
DATA=OUT/'tiles';DATA.mkdir(exist_ok=True)
BASE='https://dap.ceda.ac.uk/neodc/forestscan/data/french_guiana/nourages/ALS-Nouragues-2019-PerPlot/'
RADIUS=100;MARGIN=20;MAX_BYTES=700_000_000;MAX_FILE=120_000_000
T=Transformer.from_crs(4326,2972,always_xy=True)
SITES={k:np.asarray(T.transform(lon,lat),float) for k,lon,lat in [('paper_station',-52.675,4.041666666666667),('AntWeb_COPAS_locality',-52.67283,4.03792)]}
report={'status':'START','scope':'Locality-only engineering screen, no exact tower linkage or biological association','radius_m':RADIUS,'ground_margin_m':MARGIN,'ground_interpolation':'class 2 points, median 2m cells, linear TIN with nearest cell <=5m; no extrapolation','limits':['Nominal LAS bounds and observed returns do not establish ray-traced free air.','Ground class required; no height model if unavailable.','Return histograms are sensor sampling distributions, not PAVD, vegetation volume or flight occupancy.','The two centers are separate locality references, not Red and Green towers.'],'tiles':[],'sites':{}}
def save():
    (OUT/'receipt.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print('NOURAGUES_POINTS '+json.dumps(report,allow_nan=False),flush=True)
def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def get_small(url,cap=5_000_000):
    with requests.get(url,stream=True,timeout=(20,60)) as q:
        q.raise_for_status()
        b=bytearray()
        for v in q.iter_content(65536):
            b.extend(v)
            if len(b)>cap:raise ValueError('small download cap')
        return bytes(b)
def bat_intake():
    # Retry only source encoding, verify every source byte first.
    m=json.loads(get_small('https://zenodo.org/api/records/13883739'))
    want={'FrenchGuianaBatIDs.csv','README.txt'}
    rows=[]
    for f in m['files']:
        if f['key'] not in want:continue
        b=get_small(f['links']['self'])
        alg,digest=f['checksum'].split(':',1)
        assert len(b)==int(f['size']) and hashlib.new(alg,b).hexdigest()==digest
        rec={'name':f['key'],'sha256':hashlib.sha256(b).hexdigest(),'size':len(b)}
        for enc in ('utf-8-sig','cp1252'):
            try:txt=b.decode(enc);rec['encoding']=enc;break
            except UnicodeDecodeError:continue
        else:raise UnicodeError('no pinned decoder')
        if f['key'].endswith('.csv'):
            import io
            d=pd.read_csv(io.StringIO(txt),low_memory=False)
            rec.update(rows=len(d),columns=list(d.columns),missing={str(k):int(v) for k,v in d.isna().sum().items()},coordinate_fields=[str(k) for k in d.columns if re.fullmatch(r'lat|lon|long|latitude|longitude|gps|easting|northing',str(k),re.I)])
            if {'COLOR','POS','LAT','LON'}.issubset(d.columns):
                pairs=d.groupby(['COLOR','POS','LAT','LON'],dropna=False).size().reset_index(name='rows')
                rec['coordinate_pair_count']=len(pairs)
                rec['coordinates_by_tower_and_height']=pairs.sort_values('rows',ascending=False).head(40).to_dict('records')
        else:
            rec['coordinate_height_effort_mentions']=[x[:2500] for x in txt.splitlines() if re.search(r'coord|\bLAT\b|\bLON\b|latitude|longitude|tower|height|effort|hour|detector|microphone|time zone|timezone',x,re.I)][:70]
        rows.append(rec)
    assert {v['name'] for v in rows}==want
    report['bat_raw_metadata']={'status':'VERIFIED','files':rows}
try:bat_intake()
except Exception as e:report['bat_raw_metadata']={'status':'STOP','error':type(e).__name__+': '+str(e)[:220]}
def download(h):
    from urllib.parse import unquote,urlsplit
    url=h['url'];assert url.startswith(BASE)
    name=Path(unquote(urlsplit(url).path)).name
    assert name.lower().endswith(('.las','.laz'))
    dst=DATA/name
    if dst.exists():raise ValueError('duplicate tile name')
    with requests.get(url,stream=True,timeout=(30,90),headers={'Accept-Encoding':'identity'}) as q:
        q.raise_for_status()
        size=0
        with dst.open('wb') as f:
            for b in q.iter_content(1024*1024):
                size+=len(b)
                if size>MAX_FILE or report.get('downloaded_bytes',0)+size>MAX_BYTES:raise ValueError('point file byte cap')
                f.write(b)
    report['downloaded_bytes']=report.get('downloaded_bytes',0)+size
    rec={'url':url,'size':size,'sha256':sha(dst)}
    with dst.open('rb') as f:header=f.read(375)
    assert hashlib.sha256(header).hexdigest()==h['sha256_header']
    with laspy.open(dst) as f:
        hd=f.header
        assert int(hd.point_count)==int(h['point_count'])
        assert np.allclose(hd.mins,[h['xmin'],h['ymin'],h['zmin']],atol=.001,rtol=0)
        assert np.allclose(hd.maxs,[h['xmax'],h['ymax'],h['zmax']],atol=.001,rtol=0)
        crs=hd.parse_crs()
        if crs is not None:
            hcrs=crs.to_2d()
            report['embedded_crs_diagnostic']={'crs':str(crs),'horizontal_crs':str(hcrs),'wkt':hcrs.to_wkt()[:5000],'epsg':hcrs.to_epsg()}
            if not hcrs.equals(CRS.from_epsg(2972),ignore_axis_order=True):
                assert hcrs.is_projected and all(abs(a.unit_conversion_factor-1)<1e-9 for a in hcrs.axis_info[:2]),'not projected metric CRS'
                probe=Transformer.from_crs(4326,hcrs,always_xy=True,allow_ballpark=False)
                ll=[(-52.675,4.041666666666667),(-52.67283,4.03792),(-52.68,4.08)]
                shifts=[float(np.linalg.norm(np.asarray(probe.transform(*p))-np.asarray(T.transform(*p)))) for p in ll]
                report['embedded_crs_diagnostic'].update(shifts_m=shifts,transform_accuracy_m=probe.accuracy)
                if max(shifts)>1:raise ValueError('embedded horizontal CRS differs by >1m from catalogue; recompute support before processing')
            # Retain catalogue frame only when independently verified equivalent to <=1m at local probes.
            prior=report.get('validated_horizontal_crs_wkt')
            if prior and not CRS.from_wkt(prior).equals(hcrs,ignore_axis_order=True):raise ValueError('inconsistent tile horizontal CRS')
            report['validated_horizontal_crs_wkt']=hcrs.to_wkt()
        rec.update(point_count=int(hd.point_count),embedded_crs=str(crs) if crs is not None else None,crs_basis='embedded' if crs is not None else 'catalogue EPSG:2972 and header bounds',point_format=int(hd.point_format.id),dimensions=list(hd.point_format.dimension_names))
    report['tiles'].append(rec);save()
    return dst
def circle_grid(center,cell):
    # Grid-cell centers inside fixed radius, not full boundary pixels.
    q=np.arange(-RADIUS+cell/2,RADIUS,cell)
    x,y=np.meshgrid(q,q);mask=x*x+y*y<=RADIUS**2
    return np.column_stack((x[mask]+center[0],y[mask]+center[1]))
def metrics(p,center):
    # x,y,z,class,return_number,point_source_id. Withheld already removed.
    d=np.hypot(p[:,0]-center[0],p[:,1]-center[1])
    core=p[d<=RADIUS];g=p[p[:,3]==2]
    rec={'returns_in_circle':int(len(core)),'ground_returns_with_margin':int(len(g)),'class_counts':{str(int(k)):int(v) for k,v in zip(*np.unique(core[:,3],return_counts=True))},'return_density_m2':float(len(core)/(np.pi*RADIUS**2))}
    # Coverage by any observed return at fixed 5m cell. This is not observed free air.
    grid=circle_grid(center,5)
    def key(a):return np.floor((a-center+RADIUS)/5).astype(int)
    k=set(map(tuple,key(core[:,:2])))
    rec['return_cell_coverage_5m']=float(np.mean([tuple(q) in k for q in key(grid)]))
    if len(g)<50:
        rec['status']='GROUND_CLASS_SUPPORT_STOP';return rec,None
    # Spatial binning in local projected coordinates.
    xy=g[:,:2]-center
    df=pd.DataFrame({'ix':np.floor(xy[:,0]/2).astype(int),'iy':np.floor(xy[:,1]/2).astype(int),'x':xy[:,0],'y':xy[:,1],'z':g[:,2]})
    v=df.groupby(['ix','iy'],sort=True)[['x','y','z']].median().to_numpy()
    rec['ground_grid_cells_2m']=len(v)
    if len(v)<20:rec['status']='GROUND_GRID_SUPPORT_STOP';return rec,None
    interp=LinearNDInterpolator(v[:,:2],v[:,2],fill_value=np.nan)
    tree=cKDTree(v[:,:2])
    def dtm(xy):
        local=xy-center
        z=np.asarray(interp(local),float)
        near=tree.query(local,k=1)[0]
        return np.where(near<=5,z,np.nan)
    gz=dtm(grid)
    rec['terrain_support_5m_grid']=float(np.isfinite(gz).mean())
    ground=dtm(core[:,:2])
    height=core[:,2]-ground
    valid=np.isfinite(height)&(height>=-1)&(height<=100)
    rec['height_supported_return_fraction']=float(valid.mean()) if len(core) else 0
    rec['height_outlier_count']=int((np.isfinite(height)&~valid).sum())
    if rec['terrain_support_5m_grid']<.8 or rec['return_cell_coverage_5m']<.8 or rec['height_supported_return_fraction']<.8:
        rec['status']='LOCAL_RETURN_OR_TERRAIN_SUPPORT_STOP';return rec,None
    veg=valid&(core[:,3]!=2)&(height>0)
    first=veg&(core[:,4]==1)
    if not first.any():rec['status']='NO_FIRST_VEGETATION_RETURNS';return rec,None
    rec['first_return_H98_m']=float(np.quantile(height[first],.98))
    rec['first_return_height_quantiles_m']={str(q):float(np.quantile(height[first],q)) for q in (.1,.25,.5,.75,.9,.95,.98)}
    bins=np.arange(0,105,5)
    cnt=np.histogram(height[veg],bins=bins)[0]
    firstcnt=np.histogram(height[first],bins=bins)[0]
    rec['vegetation_returns']=int(veg.sum());rec['first_vegetation_returns']=int(first.sum())
    rec['return_profile_5m']=[{'z_low':int(a),'z_high':int(a+5),'returns':int(n),'first_returns':int(m)} for a,n,m in zip(bins[:-1],cnt,firstcnt)]
    rec['point_source_ids']=len(np.unique(core[:,5]))
    rec['status']='LOCAL_RETURN_PROFILE_READY'
    arr=np.column_stack((core[veg,:2]-center,height[veg],core[veg,3:5]))
    return rec,arr
def main():
    source=Path('prior/headers.json')
    h=json.loads(source.read_text())
    assert len(h)==495 and all(x['status']=='OK' for x in h)
    report['source_headers_sha256']=sha(source)
    hits=[v for v in h if any(box(v['xmin'],v['ymin'],v['xmax'],v['ymax']).intersects(Point(*c).buffer(RADIUS+MARGIN)) for c in SITES.values())]
    assert 0<len(hits)<=16
    report['selected_tile_count']=len(hits);save()
    chunks={k:[] for k in SITES}
    for hit in hits:
        p=download(hit)
        with laspy.open(p) as f:
            for v in f.chunk_iterator(500000):
                x=np.asarray(v.x);y=np.asarray(v.y);z=np.asarray(v.z)
                cl=np.asarray(v.classification);rn=np.asarray(v.return_number);sid=np.asarray(v.point_source_id)
                keep=~np.asarray(v.withheld,dtype=bool)
                for k,c in SITES.items():
                    use=keep&((x-c[0])**2+(y-c[1])**2<=(RADIUS+MARGIN)**2)
                    if use.any():chunks[k].append(np.column_stack((x[use],y[use],z[use],cl[use],rn[use],sid[use])))
        p.unlink()
    for k,c in SITES.items():
        if not chunks[k]:report['sites'][k]={'status':'NO_RETURNS'};continue
        p=np.concatenate(chunks[k],axis=0)
        # Exact duplicate records can occur in overlapping tile edges; remove same XYZ/class/return/source.
        n=len(p);p=np.unique(p,axis=0)
        rec,arr=metrics(p,c)
        rec['exact_duplicate_records_removed']=n-len(p)
        if arr is not None:
            path=OUT/(k+'_normalized_returns.npz')
            # Bounded artifact: retain the exact local height-normalized returns, not full LAZ.
            np.savez_compressed(path,columns=np.array(['east_offset_m','north_offset_m','height_above_ground_m','classification','return_number']),points=arr.astype(np.float32))
            rec['normalized_return_artifact_sha256']=sha(path)
        report['sites'][k]=rec
    report['status']='LOCALITY_PROCESSING_COMPLETE';save()
try:main()
except Exception as e:report.update(status='SOURCE_OR_QC_STOP',error_type=type(e).__name__,error=str(e)[:300]);save();raise

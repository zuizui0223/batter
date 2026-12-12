"""Bounded source/crosswalk/catalog audit. No ecological response fit."""
import csv, hashlib, io, json, urllib.parse, urllib.request, zipfile, re
from pathlib import Path
from collections import Counter
import pandas as pd
from shapely.geometry import Point, Polygon, box
from shapely.ops import transform, unary_union
from pyproj import Transformer

HERE=Path(__file__).resolve().parent
OUT=HERE/'gate_output'
OUT.mkdir(exist_ok=True)
receipt={'status':'CATALOG_ONLY','requests':[],'errors':{},'scope':'Candidate thesis coordinates; no confirmed canopy GPS, no raw LAS/LAZ, no ecological fit.'}
def get(url, cap=50_000_000):
    with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent':'BDFFP public research source audit','Accept':'*/*'}), timeout=45) as f:
        b=f.read(cap+1)
    if len(b)>cap: raise ValueError('size cap')
    receipt['requests'].append({'url':url,'size':len(b),'sha256':hashlib.sha256(b).hexdigest()})
    return b
def jget(url,cap=20_000_000): return json.loads(get(url,cap))
def record_error(k,e): receipt['errors'][k]=type(e).__name__+': '+str(e)[:400]
sites=pd.read_csv(HERE/'yoh_thesis_coordinates_candidate.csv')
assert len(sites)==160 and not sites.duplicated(['transect','proposed_signed_edge_m']).any()
assert set(sites.groupby('transect').size())=={40}
receipt['coordinate_source']={'n':len(sites),'missing_expected':4,'proposed_distance_rule':'station_m - 1000; not independently verified with source GPS crosswalk','bbox_1515_inside':int(sites.lon.between(-60.215,-59.7625).mul(sites.lat.between(-2.98306,-2.32)).sum())}
# Reuse pinned public source, not a new inferred download URL.
try:
    base='https://datadryad.org'
    m=jget(base+'/api/v2/versions/179518/files')
    manifest={Path(x['path']).name:x for x in m['_embedded']['stash:files']}
    blob=get(base+'/api/v2/versions/179518/download',4_000_000)
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        assert z.testzip() is None
        member=next(n for n in z.namelist() if Path(n).name=='Auto_UC_species_clean.csv')
        b=z.read(member)
    assert hashlib.sha256(b).hexdigest()==manifest['Auto_UC_species_clean.csv']['digest']=='cd4dd59e8e6ad93ed60bcd2c568f997cd97b7872846f1377bdd47f84749900c7'
    d=pd.read_csv(io.BytesIO(b))
    assert len(d)==2664
    keys=d[['Location','Transect','Distance']].drop_duplicates()
    c=keys.merge(sites,left_on=['Location','Transect','Distance'],right_on=['location','transect','proposed_signed_edge_m'],how='left',validate='one_to_one',indicator=True)
    c.to_csv(OUT/'candidate_key_join.csv',index=False)
    receipt['clean']={'rows':len(d),'distinct_keys':len(keys),'candidate_matches':int((c['_merge']=='both').sum()),'unmatched_keys':c.loc[c['_merge']!='both',['Location','Transect','Distance']].to_dict('records'),'distance_values':sorted(map(int,d.Distance.unique())),'columns':list(d.columns),'actual_effort_verified':False}
except Exception as e: record_error('clean',e)
# Latest version is a separate schema check. Never infer GPS from file names.
try:
    base='https://datadryad.org'
    ds=jget(base+'/api/v2/datasets/doi%3A'+urllib.parse.quote('10.5061/dryad.0vt4b8h2d',safe=''))
    def href(o,k): return urllib.parse.urljoin(base,o['_links'][k]['href'])
    vv=jget(href(ds,'stash:versions'))['_embedded']['stash:versions']
    v=max((v for v in vv if v.get('publicationDate')),key=lambda v:int(v['versionNumber']))
    fs=jget(href(v,'stash:files'))['_embedded']['stash:files']
    receipt['latest']={'version':v['versionNumber'],'files':[{k:x.get(k) for k in ('path','size','digest','digestType')} for x in fs]}
    assert sum(int(x['size']) for x in fs)<45_000_000
    raw=get(href(v,'stash:download'),50_000_000)
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
        info={Path(n).name:n for n in z.namelist() if not n.endswith('/')}
        audits=[]
        for x in fs:
            n=Path(x['path']).name
            if not n.lower().endswith('.csv'):continue
            b=z.read(info[n])
            assert len(b)==int(x['size']) and hashlib.new(str(x['digestType']).replace('-','').lower(),b).hexdigest()==x['digest'].lower()
            frame=pd.read_csv(io.BytesIO(b),nrows=50,encoding='utf-8-sig')
            cols=list(frame.columns)
            audits.append({'name':n,'sha256':hashlib.sha256(b).hexdigest(),'columns':cols,'candidate_coordinate_columns':[k for k in cols if re.search(r'(^|[^a-z])(lat|latitude|lon|long|longitude|gps|easting|northing)([^a-z]|$)',k,re.I)],'candidate_effort_columns':[k for k in cols if re.search(r'effort|uptime|duration|recording.?time',k,re.I)]})
        receipt['latest']['schema']=audits
except Exception as e: record_error('latest',e)
# CMR granule geometry is only a catalog screen. Do not claim real scan coverage
# from bounding boxes or even tile polygons; require actual lidar footprint and returns.
CMR='https://cmr.earthdata.nasa.gov/search/'
to_utm=Transformer.from_crs('EPSG:4326','EPSG:32720',always_xy=True).transform
def query(path,params):return jget(CMR+path+'?'+urllib.parse.urlencode(params))
def geometry(g):
    polys=[]
    for group in g.get('polygons',[]):
        for s in group:
            z=list(map(float,s.split()))
            if len(z)>=6 and len(z)%2==0:
                p=Polygon([(z[i+1],z[i]) for i in range(0,len(z),2)])
                if p.is_valid and p.area>0:polys.append(p)
    if polys:return unary_union(polys),'polygon'
    for s in g.get('boxes',[]):
        a,b,c,d=map(float,s.split())
        if a<c and b<d:polys.append(box(b,a,d,c))
    if polys:return unary_union(polys),'bounding_box'
    return None,'none'
for short in ['Forested_Areas_Amazonas_Brazil_1515','LiDAR_Forest_Inventory_Brazil_1644']:
    try:
        c=query('collections.json',{'short_name':short,'provider':'ORNL_CLOUD'})['feed']['entry']
        assert len(c)==1,(short,len(c))
        cid=c[0]['id']
        params={'collection_concept_id':cid,'page_size':200,'page_num':1}
        if short.endswith('1644'):
            params['bounding_box']='-60.125,-2.400,-59.880,-2.310'
        granules=[]
        for page in range(1,21):
            params['page_num']=page
            batch=query('granules.json',params)['feed']['entry']
            granules.extend(batch)
            if len(batch)<200:break
        else: raise ValueError('pagination cap')
        (OUT/(short+'_granules.json')).write_text(json.dumps(granules))
        candidates=[];meta_files=[]
        for g in granules:
            links=[x.get('href','') for x in g.get('links',[]) if isinstance(x,dict)]
            name=g.get('producer_granule_id') or g.get('title','')
            if re.search(r'footprint|inventory',name,re.I) or any(re.search(r'footprints?\.(zip|kmz)|tile_inventory\.(csv|kmz)',x,re.I) for x in links):
                meta_files.append({'name':name,'links':links})
            if not re.search(r'\.la[sz](?:$|\?)',name,re.I) and not any(re.search(r'\.la[sz](?:$|\?)',x,re.I) for x in links):continue
            geom,kind=geometry(g)
            if geom is not None:
                candidates.append((g,transform(to_utm,geom),kind))
        summary={'collection':cid,'returned_granules':len(granules),'pointcloud_granules_with_geometry':len(candidates),'metadata_files':meta_files}
        led=[]
        for s in sites.itertuples():
            p=transform(to_utm,Point(s.lon,s.lat))
            for g,geom,kind in candidates:
                for radius in [100,250,500]:
                    buf=p.buffer(radius)
                    if not geom.intersects(buf):continue
                    led.append({'point':s.thesis_point,'transect':s.transect,'radius_m':radius,'granule':g.get('producer_granule_id',g.get('title')),'geometry_kind':kind,'catalog_fraction':geom.intersection(buf).area/buf.area,'time_start':g.get('time_start'),'time_end':g.get('time_end')})
        pd.DataFrame(led,columns=['point','transect','radius_m','granule','geometry_kind','catalog_fraction','time_start','time_end']).to_csv(OUT/(short+'_catalog_matches.csv'),index=False)
        summary['candidate_points_by_radius']={str(r):len({x['point'] for x in led if x['radius_m']==r}) for r in [100,250,500]}
        summary['geometry_kinds']=dict(Counter(k for _,_,k in candidates))
        receipt[short]=summary
    except Exception as e:record_error(short,e)
receipt['status']='CATALOG_ONLY_PARTIAL' if receipt['errors'] else 'CATALOG_ONLY_COMPLETE'
(OUT/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False))
print('BDFFP_GATE',json.dumps(receipt,allow_nan=False),flush=True)

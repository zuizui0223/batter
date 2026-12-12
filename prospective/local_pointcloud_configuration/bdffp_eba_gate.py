"""EBA 2016–2018 flight polygon source gate (no LAZ download or biological fit)."""
from pathlib import Path
import json, hashlib, urllib.request, urllib.parse, zipfile, io
import pandas as pd
import geopandas as gpd
from shapely import make_valid
from shapely.geometry import Point,box
from shapely.ops import unary_union
from pyproj import Transformer
HERE=Path(__file__).resolve().parent
OUT=HERE/'eba_gate_output';OUT.mkdir(exist_ok=True)
DATA=OUT/'source';DATA.mkdir(exist_ok=True)
# Pinned final 2021-06 summary; separately published raw points DOI 10.5281/zenodo.7636454.
RECORD=4968706
r={'status':'START','record':RECORD,'doi':'10.5281/zenodo.4968706','raw_pointcloud_record':7636454,'limits':['Catalog nominal flight polygon coverage only. Candidate positions and exact date/disturbance/return support unverified.','No large raw archive or biological outcomes used.']}
def get(url,cap):
    assert urllib.parse.urlparse(url).scheme=='https'
    with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Academic dataset provenance audit','Accept':'*/*'}),timeout=90) as f:
        b=f.read(cap+1)
    if len(b)>cap:raise ValueError('download cap')
    return b
def sha(b):return hashlib.sha256(b).hexdigest()
try:
    m=json.loads(get(f'https://zenodo.org/api/records/{RECORD}',2_000_000))
    assert str(m['id'])==str(RECORD) and 'summary of airborne lidar transects' in m['metadata']['title'].lower()
    files=m['files'];r['manifest']=[{'key':x['key'],'size':x['size'],'checksum':x['checksum']} for x in files]
    assert sum(int(x['size']) for x in files)<=100_000_000
    for f in files:
        name=Path(f['key']).name
        assert name==f['key']
        if Path(name).suffix.lower() not in {'.shp','.shx','.dbf','.prj','.cpg','.gpkg','.zip'}:continue
        b=get(f['links']['self'],100_000_000)
        method,digest=f['checksum'].split(':',1)
        assert len(b)==int(f['size']) and hashlib.new(method,b).hexdigest()==digest
        if name.lower().endswith('.zip'):
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                assert z.testzip() is None
                assert sum(x.file_size for x in z.infolist())<=150_000_000
                for item in z.infolist():
                    p=Path(item.filename)
                    if item.is_dir() or p.suffix.lower() not in {'.shp','.shx','.dbf','.prj','.cpg','.gpkg'}:continue
                    (DATA/p.name).write_bytes(z.read(item))
        else:(DATA/name).write_bytes(b)
        r.setdefault('verified_files',[]).append({'name':name,'sha256':sha(b)})
    paths=list(DATA.glob('*.shp'))+list(DATA.glob('*.gpkg'))
    assert len(paths)==1,[p.name for p in paths]
    g=gpd.read_file(paths[0]);assert g.crs is not None
    r.update(n_features=len(g),original_crs=str(g.crs),columns=[str(c) for c in g.columns],geometry_types=g.geom_type.value_counts().to_dict())
    assert len(g)>0 and not g.geometry.isna().any()
    r['invalid_original']=int((~g.is_valid).sum())
    g['geometry']=g.geometry.map(make_valid)
    assert g.is_valid.all() and (~g.is_empty).all() and (g.geom_type.isin(['Polygon','MultiPolygon','GeometryCollection'])).all()
    g=g.to_crs(4326)
    target=box(-60.14,-2.42,-59.86,-2.30)
    nearby=g[g.intersects(target)].copy()
    r['regional_features']=len(nearby)
    U=nearby.to_crs(32720)
    union=unary_union(U.geometry.tolist())
    sites=pd.read_csv(HERE/'yoh_thesis_coordinates_candidate.csv');assert len(sites)==160
    p=Transformer.from_crs(4326,32720,always_xy=True)
    rows=[]
    for s in sites.itertuples():
        pt=Point(*p.transform(s.lon,s.lat))
        for radius in [100,250,500]:
            buf=pt.buffer(radius)
            frac=union.intersection(buf).area/buf.area
            h=U[U.intersects(buf)]
            rows.append({'point':s.thesis_point,'transect':s.transect,'radius_m':radius,'nominal_fraction':frac,'feature_indices':','.join(map(str,h.index))})
    d=pd.DataFrame(rows);d.to_csv(OUT/'site_coverage.csv',index=False)
    r['summary']={str(rad):{'any_overlap':int(x.nominal_fraction.gt(0).sum()),'at_least_80_percent':int(x.nominal_fraction.ge(.8).sum()),'maximum_coverage':float(x.nominal_fraction.max())} for rad,x in d.groupby('radius_m')}
    if len(nearby):
        # Save only near-region attribute records and georeferenced geometry.
        nearby.to_file(OUT/'regional_features.geojson',driver='GeoJSON')
    r['status']='NOMINAL_SCREEN_COMPLETE'
except Exception as e:
    r.update(status='SOURCE_OR_SCHEMA_STOP',error_type=type(e).__name__,error=str(e)[:400])
(OUT/'receipt.json').write_text(json.dumps(r,indent=2,allow_nan=False,default=lambda v:v.item())+'\n')
print('BDFFP_EBA_GATE '+json.dumps(r,allow_nan=False,default=lambda v:v.item()),flush=True)

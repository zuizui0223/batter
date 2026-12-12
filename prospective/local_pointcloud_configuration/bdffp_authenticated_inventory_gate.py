"""Check official public footprint KMZ, not catalog-wide rectangles."""
from pathlib import Path
import csv, hashlib, io, json, re, urllib.parse, urllib.request, zipfile, xml.etree.ElementTree as ET
import os, logging
logging.disable(logging.CRITICAL)
from shapely.geometry import Polygon, Point, box
from shapely import make_valid, is_valid_reason
from collections import Counter
from shapely.ops import transform, unary_union
from pyproj import Transformer

here=Path(__file__).resolve().parent
out=here/'authenticated_inventory_output';out.mkdir(exist_ok=True)
sites=list(csv.DictReader((here/'yoh_thesis_coordinates_candidate.csv').open()))
assert len(sites)==160
r={'status':'FOOTPRINT_SCREEN_ONLY','sources':{},'limits':['Candidate thesis crosswalk; not verified canopy GPS.','KMZ coverage is nominal; point-return coverage and time/disturbance gates still required.','1644 inventory tiles, if available, are tile bounds, not observed flight coverage.']}
utm=Transformer.from_crs(4326,32720,always_xy=True).transform
target=box(-60.14,-2.42,-59.86,-2.30)
public1515='https://data.ornldaac.earthdata.nasa.gov/public/global_vegetation/Forested_Areas_Amazonas_Brazil/comp/amazonas_lidar_footprints.kmz'
def get(url,cap=30_000_000):
    allowed='https://data.ornldaac.earthdata.nasa.gov/protected/cms/LiDAR_Forest_Inventory_Brazil/data/'
    if not url.startswith(allowed) or url[len(allowed):] not in ('cms_brazil_lidar_tile_inventory.kmz','cms_brazil_lidar_tile_inventory.csv'):
        raise ValueError('unexpected NASA inventory URL')
    if not os.getenv('EARTHDATA_TOKEN'):raise RuntimeError('STOP_NO_SECRET')
    import earthaccess
    auth=earthaccess.login(strategy='environment',persist=False)
    if not auth.authenticated:raise RuntimeError('STOP_AUTHENTICATION')
    session=earthaccess.get_requests_https_session()
    with session.get(url,stream=True,timeout=(30,45)) as resp:
        r.setdefault('http_status',{})[url.split('/')[-1]]=resp.status_code
        if resp.status_code!=200:raise RuntimeError('HTTP_'+str(resp.status_code))
        chunks=[];size=0
        for chunk in resp.iter_content(65536):
            size+=len(chunk)
            if size>cap:raise ValueError('byte cap')
            chunks.append(chunk)
        return b''.join(chunks),url
def load_kmz(url):
    b,final=get(url)
    polygons=[];envelopes=[];total=0;invalid=0;repaired=0;unrecoverable=0;reasons=Counter()
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        members=[n for n in z.namelist() if n.lower().endswith('.kml')]
        assert members
        for n in members:
            root=ET.fromstring(z.read(n))
            for pm in root.findall('.//{*}Placemark'):
                name=pm.findtext('./{*}name') or ''
                attrs={x.get('name',''):x.findtext('./{*}value') for x in pm.findall('.//{*}Data')}
                attrs.update({x.get('name',''):x.text for x in pm.findall('.//{*}SimpleData')})
                desc=pm.findtext('./{*}description') or ''
                for node in pm.findall('.//{*}Polygon'):
                    total+=1
                    def ring(p):
                        t=p.findtext('.//{*}coordinates') or ''
                        return [tuple(map(float,v.split(',')[:2])) for v in t.split() if ',' in v]
                    outer=node.find('./{*}outerBoundaryIs')
                    if outer is None:invalid+=1;unrecoverable+=1;continue
                    holes=[ring(x) for x in node.findall('./{*}innerBoundaryIs')]
                    xy=ring(outer)
                    if len(xy)<4:invalid+=1;unrecoverable+=1;continue
                    p=Polygon(xy,holes)
                    if p.envelope.intersects(target):envelopes.append(transform(utm,p.envelope))
                    if not p.is_valid or p.area<=0:
                        invalid+=1;reasons[is_valid_reason(p).split('[')[0]]+=1
                        p=make_valid(p)
                        if p.is_empty or p.area<=0 or not p.is_valid:
                            unrecoverable+=1;continue
                        repaired+=1
                    if p.intersects(target):
                        polygons.append((name,attrs,desc[:1000],transform(utm,p)))
    return polygons,envelopes,{'url':url,'final_url':final.split('?')[0],'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'all_polygons':total,'original_invalid_polygons':invalid,'repaired_polygons':repaired,'unrecoverable_polygons':unrecoverable,'invalid_reasons':dict(reasons),'near_region_polygons':len(polygons),'near_region_envelopes':len(envelopes)}
def assess(label,url):
    try:
        pp,envelopes,meta=load_kmz(url)
        assert meta['all_polygons']>0
        union=unary_union([x[3] for x in pp]); envelope_union=unary_union(envelopes)
        rows=[];by={}
        for rad in (100,250,500):
            n=0;covered80=0;centers=0;env_n=0;env80=0
            for s in sites:
                p=transform(utm,Point(float(s['lon']),float(s['lat'])))
                b=p.buffer(rad)
                frac=union.intersection(b).area/b.area
                hits=[{'name':x[0],'metadata':x[1],'description':x[2]} for x in pp if x[3].intersects(b)]
                envfrac=envelope_union.intersection(b).area/b.area
                if envfrac>0:env_n+=1
                if envfrac>=.8:env80+=1
                if frac>0:n+=1
                if frac>=.8:covered80+=1
                if union.covers(p):centers+=1
                rows.append({'point':s['thesis_point'],'transect':s['transect'],'radius_m':rad,'nominal_union_fraction':frac,'envelope_union_fraction':envfrac,'hits':hits})
            by[str(rad)]={'any_overlap':n,'at_least_80_percent':covered80,'center_inside':centers,'envelope_any_overlap':env_n,'envelope_at_least_80_percent':env80}
        (out/(label+'_site_coverage.json')).write_text(json.dumps(rows))
        r['sources'][label]={**meta,'counts':by,'status':'NOMINAL_SCREEN_PARTIAL' if meta['unrecoverable_polygons'] else 'NOMINAL_SCREEN_COMPLETE'}
    except Exception as e:r['sources'][label]={'url':url,'status':'ACCESS_OR_SCHEMA_STOP','error':type(e).__name__+(':'+str(e) if isinstance(e,RuntimeError) and (str(e).startswith('HTTP_') or str(e).startswith('STOP_')) else '')}
# Same NASA Earthdata repository credential used by earlier successful GEDI workflow.
# Only inventory metadata, never fetch entire LAZ tiles in this gate.
root='https://data.ornldaac.earthdata.nasa.gov/protected/cms/LiDAR_Forest_Inventory_Brazil/data/'
r['token_present']=bool(os.getenv('EARTHDATA_TOKEN'))
try:
    b,_=get(root+'cms_brazil_lidar_tile_inventory.csv')
    table=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
    r['csv_inventory']={'sha256':hashlib.sha256(b).hexdigest(),'size':len(b),'rows':len(table),'columns':list(table[0]) if table else []}
except Exception as e:
    r['csv_inventory']={'status':'ACCESS_OR_SCHEMA_STOP','error':type(e).__name__+(':'+str(e) if isinstance(e,RuntimeError) and (str(e).startswith('HTTP_') or str(e).startswith('STOP_')) else '')}
assess('1644_tile_inventory',root+'cms_brazil_lidar_tile_inventory.kmz')
(out/'receipt.json').write_text(json.dumps(r,indent=2,allow_nan=False))
print('AUTH_INVENTORY_GATE',json.dumps(r,allow_nan=False),flush=True)

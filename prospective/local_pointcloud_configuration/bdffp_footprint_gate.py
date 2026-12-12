"""Check official public footprint KMZ, not catalog-wide rectangles."""
from pathlib import Path
import csv, hashlib, io, json, re, urllib.parse, urllib.request, zipfile, xml.etree.ElementTree as ET
from shapely.geometry import Polygon, Point, box
from shapely import make_valid, is_valid_reason
from collections import Counter
from shapely.ops import transform, unary_union
from pyproj import Transformer

here=Path(__file__).resolve().parent
out=here/'footprint_output';out.mkdir(exist_ok=True)
sites=list(csv.DictReader((here/'yoh_thesis_coordinates_candidate.csv').open()))
assert len(sites)==160
r={'status':'FOOTPRINT_SCREEN_ONLY','sources':{},'limits':['Candidate thesis crosswalk; not verified canopy GPS.','KMZ coverage is nominal; point-return coverage and time/disturbance gates still required.','1644 inventory tiles, if available, are tile bounds, not observed flight coverage.']}
utm=Transformer.from_crs(4326,32720,always_xy=True).transform
target=box(-60.14,-2.42,-59.86,-2.30)
public1515='https://data.ornldaac.earthdata.nasa.gov/public/global_vegetation/Forested_Areas_Amazonas_Brazil/comp/amazonas_lidar_footprints.kmz'
def get(url,cap=30_000_000):
    assert urllib.parse.urlparse(url).scheme=='https'
    with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'BDFFP research public catalog','Accept':'*/*'}),timeout=50) as f:
        b=f.read(cap+1);final=f.geturl()
    if len(b)>cap:raise ValueError('byte cap')
    return b,final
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
    except Exception as e:r['sources'][label]={'url':url,'status':'ACCESS_OR_SCHEMA_STOP','error':type(e).__name__+': '+str(e)[:500]}
assess('1515_flight_footprints',public1515)
# Discover actual 1644 public inventory link from previous run, no guessed protected download.
try:
    entries=json.loads((Path('prior')/'LiDAR_Forest_Inventory_Brazil_1644_granules.json').read_text())
    links=sorted({x.get('href','') for g in entries for x in g.get('links',[]) if isinstance(x,dict)})
    r['1644_catalog_inventory_candidates']=[{'name':g.get('producer_granule_id',g.get('title')),'id':g.get('id')} for g in entries]
    r['1644_inventory_links']=[x for x in links if 'inventory' in x.lower() and x.startswith('https://')]
    urls=[x for x in links if '/public/' in x and x.lower().endswith('.kmz') and 'inventory' in x.lower()]
    if not urls:
        # Official CMR query without the spatial filter for inventory granule only.
        q=urllib.parse.urlencode({'collection_concept_id':'C2398128915-ORNL_CLOUD','producer_granule_id':'*inventory*','options[producer_granule_id][pattern]':'true','page_size':50})
        b,_=get('https://cmr.earthdata.nasa.gov/search/granules.json?'+q)
        entries=json.loads(b)['feed']['entry']
        r['1644_inventory_query_count']=len(entries)
        urls=sorted({x.get('href','') for g in entries for x in g.get('links',[]) if isinstance(x,dict) and '/public/' in x.get('href','') and x.get('href','').lower().endswith('.kmz')})
    if not urls:
        urls=[x for x in links if x.startswith('https://data.ornldaac.earthdata.nasa.gov/') and x.lower().endswith('.kmz') and 'inventory' in x.lower()]
    if len(urls)!=1:raise ValueError('unique official inventory KMZ not discovered: '+str(urls))
    assess('1644_tile_inventory',urls[0])
except Exception as e:r['sources']['1644_tile_inventory']={'status':'DISCOVERY_STOP','error':type(e).__name__+': '+str(e)[:500]}
(out/'receipt.json').write_text(json.dumps(r,indent=2,allow_nan=False))
print('FOOTPRINT_GATE',json.dumps(r,allow_nan=False),flush=True)

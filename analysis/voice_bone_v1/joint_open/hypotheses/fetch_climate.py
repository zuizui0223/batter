"""Fetch NASA POWER climatologies at DB coordinates only; no guessed points."""
import pathlib,urllib.request,json,concurrent.futures
import pandas as pd
H=pathlib.Path(__file__).resolve().parent
s=pd.read_csv(H.parents[3]/'database/tables/sites.csv.gz').set_index('site_id')
sites=['Aargau','Amana','BDFFP','Bavarian','Nouragues','Thayatal','Belarus','Limousin','Redwood_CA','Apennines']
def get(f):
 r=s.loc[f]
 if pd.isna(r.lat) or pd.isna(r.lon):return [f,'missing_coordinates',r.lat,r.lon,r.coordinate_note,'']
 url=f'https://power.larc.nasa.gov/api/temporal/climatology/point?parameters=T2M,RH2M,PS&community=AG&longitude={r.lon:.6f}&latitude={r.lat:.6f}&format=JSON'
 p=H/'climate_raw'/(f+'.json')
 if not p.exists():p.write_bytes(urllib.request.urlopen(url,timeout=45).read())
 v=json.loads(p.read_text());z=v['properties']['parameter']
 assert set(z)=={'T2M','RH2M','PS'}
 rows.append(None) if False else None
 return [f,'ok',r.lat,r.lon,r.coordinate_note,url]
with concurrent.futures.ThreadPoolExecutor(4) as pool:results=list(pool.map(get,sites))
pd.DataFrame(results,columns=['forest','status','lat','lon','coordinate_note','url']).to_csv(H/'climate_sources.csv',index=False)

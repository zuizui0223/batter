from pathlib import Path
import numpy as np,pandas as pd,urllib.request,json
root=Path('../macro/environment') if Path('../macro/environment').exists() else Path('.')
env=pd.read_csv(root/'environment.csv').set_index('f')
env=env[env.lat<15]
assert len(env)==15
q=lambda k:','.join(f'{x:.5f}' for x in env[k])
url='https://api.open-meteo.com/v1/elevation?latitude='+q('lat')+'&longitude='+q('lon')
p=Path('dem_response.json')
if not p.exists():
 a=json.load(urllib.request.urlopen(url,timeout=60))
 assert len(a['elevation'])==15
 p.write_text(json.dumps(dict(query=url,sites=list(env.index),response=a)))
v=json.loads(p.read_text())
assert v['query']==url and v['sites']==list(env.index)
rows=[]
for f,alt in zip(env.index,v['response']['elevation']):
 a=json.loads(Path('thermal_power.json').read_text())[f]
 t=a['properties']['parameter']['T2M']
 assert np.isclose(t['ANN'],env.loc[f,'temperature'])
 x=[t[k] for k in 'JAN FEB MAR APR MAY JUN JUL AUG SEP OCT NOV DEC'.split()]
 rows.append([f,alt,a['geometry']['coordinates'][2],np.std(x),*x])
pd.DataFrame(rows,columns='f elevation grid_alt season jan feb mar apr may jun jul aug sep oct nov dec'.split()).to_csv('controls.csv',index=False)

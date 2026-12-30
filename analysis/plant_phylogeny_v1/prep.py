import pandas as pd,numpy as np,os,hashlib
if not os.path.exists('tree.pkl'):
 import rdata
 t=rdata.read_rda('tree.rda')['GBOTB.extended.WP']
else:
 import pickle
 t=pickle.load(open('tree.pkl','rb'))
print([hashlib.sha256(open(f,'rb').read()).hexdigest() for f in ['tree.rda','diet.gz']])
names={s.lower().replace('_',' '):i for i,s in enumerate(t['tip.label'],1)}
gen={}
for s,i in names.items():gen.setdefault(s.split()[0],[]).append(i)
edges={int(c):(int(p),v) for (p,c),v in zip(t['edge'],t['edge.length'])}
def path(i):
 l=[i]
 while i in edges:i=edges[i][0];l.append(i)
 return l[::-1]
def common(a,b):
 for i,(c,d) in enumerate(zip(a,b)):
  if c!=d:return a[:i]
 return a[:min(len(a),len(b))]
z=pd.read_csv('../environmental_ou_v1/panel.csv',index_col=0).dropna(subset=['finger','food_height','mass','family','realm'])
assert len(z)==60
d=pd.read_csv('diet.gz');d=d[d.bat.isin(z.index)].dropna(subset=['plant_height_m']);d['h']=np.log(d.plant_height_m)
assert (d.groupby(['bat','unit']).h.mean().groupby(level=0).mean()-z.food_height).abs().max()<.000051
d['unit']=pd.factorize(d.unit)[0];d[['bat','unit','plant','h']].to_csv('links.csv',index=False)
rows=[];paths=[]
for s in sorted(d.plant.unique()):
 g=s.split()[0];p=[]
 if s in names:p=path(names[s]);reason='exact'
 elif g in gen:
  p=path(gen[g][0])[:-1]
  if len(gen[g])>1:
   p=path(gen[g][0])
   for i in gen[g][1:]:p=common(p,path(i))
  reason='genus'
 else:reason='missing'
 paths.append(p);rows.append([s,g,reason,len(gen.get(g,[])),sum(edges[k][1] for k in p[1:]),p[-1] if p else None])
f=pd.DataFrame(rows,columns='plant genus match tips depth node'.split());print(f.match.value_counts(),f.query('match=="missing"').plant.tolist(),f.groupby('match').depth.describe())
print(d.unit.nunique(),f.genus.nunique(),d.drop_duplicates(['bat','plant']).shape)
f.to_csv('plants.csv',index=False)
C=np.array([[sum(edges[k][1] for k in common(a,b)[1:]) for b in paths] for a in paths])
np.savez_compressed('shared.npz',C=C)
r=pd.read_csv('diet.gz');r=r[r.bat.isin(z.index)].dropna(subset=['plant_height_m'])
assert (d.bat.values==r.bat.values).all()
units=r[['study','region']].assign(unit=d.unit.values,geocoded=r.lat.notna()&r.lon.notna()).drop_duplicates()
assert units.unit.is_unique
units.to_csv('units.csv',index=False)

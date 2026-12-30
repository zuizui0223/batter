from common import *
import xml.etree.ElementTree as et
g=pd.read_csv('global.csv');r=pd.read_csv('acoustic.csv');a=pd.read_csv('axes.csv');u=D.query("group=='core' and method=='pooled'")
assert u.index.is_unique and len(u)==48 and len(C)==20 and u.family.nunique()==5
assert np.allclose(u.ratio,np.log((u.MC3+u.PP3+u.PD3)/(u.MC5+u.PP5+u.PD5)))
assert np.allclose(u.PH,np.log((u.PP3+u.PD3)/(u.PP5+u.PD5)))
assert np.allclose(u.MC,np.log(u.MC3/u.MC5))
assert len(g)==40 and len(a)==160 and len(r)==98
assert np.allclose(r[r['mode']=='base'].partial,[.33576249,.47767478,.14845454,.08637617])
for i in range(1,4):et.parse(f'Fig{i}.svg')
for name in ['size','sonar','wing','interaction','all']:
 assert np.isclose(g.query('panel=="core" and block==@name').mean_partial.item(),a.query('panel=="core" and block==@name').partial.mean())
print('Input identities, model summaries, acoustic replay and SVG parsing passed.')
et.parse('Scale.svg')
world=pd.read_csv('world.csv',index_col=0)
assert len(world)==369 and np.allclose(world.dry,world.bio+world.eco+world.local)
b=pd.read_csv('blocks.csv')
for panel,n in [('global',260),('outside',202),('core',46),('forest',58),('bones41',41)]:
 assert set(b[b.panel==panel].n)=={n}
assert np.isclose(b.query("panel=='global' and axis=='eco' and block=='sonar'").unique.item(),.05839003)
assert np.isclose(b.query("panel=='core' and axis=='upper' and block=='wing'").unique.item(),.325623787)
m=pd.read_csv('climate.csv')
assert np.isclose(m.query("panel=='all' and model=='bio eco local' and term=='eco'").beta.item(),.083373783)
assert len(pd.read_csv('joint41.csv'))==21
print('Climate, matched blocks and joint model passed.')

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

import pandas as pd,numpy as np
from scipy.stats import false_discovery_control
d=pd.read_csv('species.csv');f=pd.read_csv('fits.csv.gz')
assert f.groupby(['panel','response','model','term']).size().eq(20).all() and np.isfinite(f.b).all()
assert len(d)==369 and d.agb.notna().all()
a=f.query('panel=="all" and response=="voice_low" and model in ["agb","rh","low","tall","sd"]')
a.assign(q=a.groupby('tree').p.transform(lambda v:false_discovery_control(v))).groupby('term')[['b','p','q']].median().to_csv('five.csv')
print(d[['freq','agb','rain','RH','rh','sd','trees','lai','low']].corr())

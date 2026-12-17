from pathlib import Path
import numpy as np
import pandas as pd
p=Path(__file__).resolve().parent
for name,counts in [('main',(101,19,17,92)),('ten',(62,12,17,56)),('omit',(89,17,16,80)),('low2',(95,17,17,86)),('noM',(97,18,17,88)),('noS',(99,18,17,90))]:
    d=pd.read_csv(p/(name+'.csv'))
    dims=(len(d),d.i.nunique(),d.j.nunique(),d.cell.nunique())
    assert all(a==b or not b for a,b in zip(dims,counts))
    assert d.groupby('i').j.nunique().min()>=2
    assert not d.duplicated(['i','panel_id']).any()
    assert (d.count_total>= (10 if name=='ten' else 5)).all()
    assert (d.effort_ratio>0).all() and d.upper_count.between(0,d.count_total).all()
    assert (d.cell==d.groupby(['i','j']).ngroup()).all()
    assert (d.i==pd.factorize(d.taxon_key,sort=True)[0]).all()
    assert (d.j==pd.factorize(d.landscape_id,sort=True)[0]).all()
    x=np.log(d.drop_duplicates('i').WL)
    assert np.allclose(d.x,(x.values[d.i]-x.mean())/x.std())
    if name=='main':assert d.count_total.sum()==4395
a=pd.read_csv(p/'diagnostics.csv')
assert np.isfinite(a.iloc[:,2:].values).all() and a.Rhat.max()<1.01 and a.bulkESS.min()>400
r=pd.read_csv(p/'results.csv').set_index('mode')
assert set(r.index)==set(a['mode'])==set('main edge ten omit wide constant low2 bb noM noS'.split())
for _,v in a[a.parameter=='beta'].iterrows():
    assert np.allclose(np.exp(v[['q025','median','q975']].to_numpy(float)),r.loc[v['mode'],['SD025','SDmedian','SD975']],rtol=1e-5)
z=pd.read_csv(p/'predictive.csv')
assert len(z)==2 and np.allclose(z.observed_r,-.4797975351) and (z.draws==4000).all()
print('v39 passed')

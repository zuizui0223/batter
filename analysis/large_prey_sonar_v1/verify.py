import pandas as pd,numpy as np
def read(s):return pd.read_csv(s+'.csv')
l=read('life');u=read('uk');d=read('diet')
assert len(l)==172 and l.n.sum()==10957 and l.days.sum()==78222
assert len(u)==11 and u.cell.nunique()==9 and u.n20.sum()==26245
assert (u.n20<=u.matched).all() and (u.mg20<=u.mg).all()
assert read('moth_month').matched.sum()==408875
assert len(d)==7 and d.valid.sum()==231 and d.n.sum()==234
assert np.allclose(read('contrast').permutations,192)
assert read('matching').gain_pct.notna().all()
assert read('sites_fixed.csv'.split('.')[0]).query('Plot_ID==1670').Latitude.item()>57
assert read('models').query('tag=="Life" and panel=="insect" and openness=="cover3"').cells.eq(83).all()
print('Verified panels and matching counts')

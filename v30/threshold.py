"""Separate training / target effects; compare like-for-like predictions."""
import numpy as np
import pandas as pd
from analysis import load, out, keys, weights
d=load()
x=d[d.cutoff==5].copy()
ten=d[d.cutoff==10].copy()
ids=keys+['forest','panel']
assert np.array_equal(x.nmin>=10,x[ids].merge(ten[ids],how='left',indicator=True)['_merge']=='both')
rows=[]
for tag,t in [('repeat5',x[x.repeat]),('repeat5_high_count',x[x.repeat&(x.nmin>=10)]),
              ('repeat10_train5',x.merge(ten[ten.repeat][ids],on=ids,validate='1:1')),('repeat10_train10',ten[ten.repeat])]:
    for mode in ['forest','dyad']:
        w=weights(t,mode)
        rows.append([tag,mode,t.forest.nunique(),len(t[keys].drop_duplicates()),len(t),
                     1-w@t.fit/(w@t.ref),w@abs(t.actual-t['mean']),w@abs(t.actual-t.linear)])
s=pd.DataFrame(rows,columns='sample weight forests pairs records mse_reduction ref_mae model_mae'.split())
print(s.round(4).to_string(index=False))
s.to_csv(out/'threshold.csv',index=False)

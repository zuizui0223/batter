import numpy as np,pandas as pd
h=pd.read_csv('links.csv');d=pd.read_csv('effects.csv');u=pd.read_csv('local.csv')
assert len(h)==396 and h.pair.nunique()==99
assert np.allclose(h.lower_up+h.upper_down,h.compression)
assert np.allclose(abs(h.gapA)-abs(h.gapB),h.compression*np.sign(h.opB-h.opA))
rows=[]
for k,v in [('all',h),('narrow',h[h.compression>0])]:
 for src in ['reg15','reg5','count','lower','upper','lowerGIFT','lowerTallo']:
  j=v.dropna(subset=[src+'A',src+'B'] if src+'A' in v else [src])
  rows.append([k,src,len(j),j.pair.nunique(),len(set(j.forestA)|set(j.forestB))])
pd.DataFrame(rows,columns='subset profile comparisons pairs forests'.split()).to_csv('coverage.csv',index=False)
for s in ['reg15','reg5']:
 t=d[(d.source==s)&(d.response=='compression')&d['case'].str.contains('absolute|relative')]
 print(s,t.groupby('predictor').beta.agg(['min','max']))
print('direct',len(u),u.bat.nunique(),sum(u.change_stature*u.change_upper>0))
print(d.query("case=='main' and predictor=='resource' and response=='compression'")[['source','beta','p']])

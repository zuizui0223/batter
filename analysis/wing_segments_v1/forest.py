import numpy as np,pandas as pd,itertools
z=pd.read_csv('panel.csv',index_col=0).dropna(subset=['capture','voice_low','mass','FA'])
x=pd.read_csv('capture.csv')
x=x[x.bat.isin(z.index)]
x.to_csv('matched.csv',index=False)
print(len(x),x.forest.nunique(),x.groupby('forest').size().to_dict())
assert np.allclose(x.groupby('bat').upper.mean().loc[z.index],z.capture)
out=[]
for term in 'MC3 MC5 PP3 PP5 PD3 PD5 MC PP PD ratio'.split():
 for omit in ['none']+sorted(x.forest.unique()):
  r=x[x.forest!=omit];r=r[r.groupby('forest').bat.transform('size')>1]
  u=r.join(z[['FA','voice_low','mass','MX',term]],on='bat').drop(columns='bat').set_index('forest')
  w=u-u.groupby(level=0).transform('mean')
  w=w/w.std()
  if np.linalg.matrix_rank(w.values[:,1:])!=5:continue
  out.append([term,omit,len(w),w.index.nunique(),np.linalg.lstsq(w.values[:,1:],w.upper,rcond=None)[0][-1]])
pd.DataFrame(out,columns=['term','omit','records','forests','b']).to_csv('within.csv',index=False)

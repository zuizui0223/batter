from stats import *
from scipy.interpolate import CubicSpline
a=np.load('warm.npz')
G=CubicSpline(a['f'],a['grid'][:,1,:],axis=0)(Z.freq.to_numpy()).T
err=abs(np.diag(G)-pd.read_csv('species.csv').exact_range).max()
assert err<.0003
print('max interpolation error m',err)
for panel,z in subsets(Z).items():
 ix=Z.index.get_indexer(z.index);g=G[np.ix_(ix,ix)]
 for block in ['family_realm','genus','mass']:
  label=z.family+'_'+z.realm if block!='genus' else z.index.str.split('_').str[0]
  if block=='mass':label=label+'_'+np.floor(z.mass/.5).astype(str)
  groups=[np.flatnonzero(label==q) for q in pd.unique(label) if sum(label==q)>1]
  gain=np.mean(np.concatenate([g.diagonal()[i]-g[np.ix_(i,i)].mean(axis=1) for i in groups]))
  print(panel,block,gain)

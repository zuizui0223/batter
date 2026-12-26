"""Exact forest-label permutation of the acoustic interaction, max over correlated GEDI metrics."""
from pathlib import Path
import itertools,numpy as np,pandas as pd
O=Path(__file__).resolve().parent
z=pd.read_csv(O/'matched_capture.csv'); F=['finger','peak','band','mass'];E=['upper30','gap','pgap','heterogeneity','upper25']
fs=sorted(z.forest.unique()); fi=z.forest.map({f:i for i,f in enumerate(fs)}).values
w=1/np.sqrt(z.groupby('forest').key.transform('size').values)
v=z[F+['center']]-z.groupby('forest')[F+['center']].transform('mean');X=v[F].values*w[:,None];Y=v.center.values*w
Q=np.linalg.qr(X,mode='reduced')[0];Y=Y-Q@(Q.T@Y);sse=Y@Y
t=z.groupby('forest')[E].first().loc[fs].values
A=X[:,[1,2]]
def score(p):
 V=t[list(p)][fi];out=[]
 for j in range(len(E)):
  M=A*V[:,j,None];M=M-Q@(Q.T@M)
  bh=np.linalg.lstsq(M,Y,rcond=None)[0];r=Y-M@bh;out.append(1-r@r/sse)
 return out
obs=np.array(score(range(len(fs))));null=np.array([score(p) for p in itertools.permutations(range(len(fs)))])
p=(null>=obs-1e-12).mean(0);adj=(null.max(1)[:,None]>=obs-1e-12).mean(0)
pd.DataFrame({'metric':E,'r2_partial':obs,'p_label':p,'p_max':adj,'permutations':len(null),'forests':len(fs)}).to_csv(O/'permutation.csv',index=False)
# Conditional same-species sensitivity: forest and species fixed effects, wing interaction in null.
z=z[z.groupby('key').forest.transform('nunique')>=2].copy();z=z[z.groupby('forest').key.transform('size')>=2]
fs=sorted(z.forest.unique());fi=z.forest.map({f:i for i,f in enumerate(fs)}).values
w=1/np.sqrt(z.groupby('forest').key.transform('size').values)
C=np.c_[pd.get_dummies(z.forest,dtype=float).values,pd.get_dummies(z.key,dtype=float).values]*w[:,None]
uu,ss,_=np.linalg.svd(C,full_matrices=False);Q=uu[:,ss>1e-9]
Y=z.center.values*w;Y=Y-Q@(Q.T@Y)
A=z[['peak','band','finger']].values*w[:,None];t=z.groupby('forest')[E].first().loc[fs].values
def score2(p):
 V=t[list(p)][fi];out=[]
 for j in range(len(E)):
  M=A*V[:,j,None];M=M-Q@(Q.T@M)
  wing=M[:,[2]];r0=Y-wing@np.linalg.lstsq(wing,Y,rcond=None)[0]
  r=Y-M@np.linalg.lstsq(M,Y,rcond=None)[0]
  out.append(1-(r@r)/(r0@r0))
 return out
obs=np.array(score2(range(len(fs))));null=np.array([score2(p) for p in itertools.permutations(range(len(fs)))])
pd.DataFrame({'metric':E,'r2_partial':obs,'p_label':(null>=obs-1e-12).mean(0),'p_max':(null.max(1)[:,None]>=obs-1e-12).mean(0),'permutations':len(null),'forests':len(fs),'species':z.key.nunique(),'rows':len(z)}).to_csv(O/'permutation_species_fe.csv',index=False)

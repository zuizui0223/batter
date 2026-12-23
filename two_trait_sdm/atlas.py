"""Factorized spatial product. Requires system libnetcdf and MD2 artifact."""
import ctypes as C,ctypes.util,sys,hashlib
import numpy as np,pandas as pd
from model import check,fit,models
check(sys.argv[1],'5150d59f4a2beb890f5dde237309534b235ef88b8cdf7306a24c50af3276f8c2')
nc=C.CDLL(ctypes.util.find_library('netcdf'))
f=C.c_int()
assert nc.nc_open(sys.argv[1].encode(),0,C.byref(f))==0
def read(name):
 i=C.c_int();assert nc.nc_inq_varid(f,name.encode(),C.byref(i))==0
 k=C.c_int();t=C.c_int();dims=(C.c_int*10)()
 assert nc.nc_inq_var(f,i,None,C.byref(t),C.byref(k),dims,None)==0
 shape=[]
 for d in dims[:k.value]:
  n=C.c_size_t()
  assert nc.nc_inq_dimlen(f,d,C.byref(n))==0
  shape.append(n.value)
 if t.value==12:
  a=(C.c_char_p*shape[0])()
  assert nc.nc_get_var_string(f,i,a)==0
  return [x.decode() for x in a]
 a=np.empty(shape,dtype='float64')
 assert nc.nc_get_var_double(f,i,C.c_void_p(a.ctypes.data))==0
 return a
names=read('species');mods=read('model');print(names,mods)
a=pd.read_csv('capture.csv')
s=a.drop_duplicates('key').set_index('key')
keys=[x for x in names if x in s.index]
b=s.loc[keys].reset_index()
ids=[names.index(x) for x in keys]
H=read('legacy_horizontal_full')[:,ids]
mask=np.isfinite(H)&(H>0)&(H<=1)
H=np.where(mask,H,np.nan)
assert np.all((H[mask]>=0)&(H[mask]<=1))
cells=pd.DataFrame({k:read(k) for k in ['lat','lon','parent_row','parent_col']})
nc.nc_close(f)
for m,cols in models.items():b[m]=fit(a,b,cols)[0]
b[['key','digit','band',*models]].to_csv('allocation.csv',index=False)
q=b.joint.to_numpy()
cube=np.stack([H*(1-q),H*q],axis=-1)
assert np.allclose(cube.sum(-1),H,equal_nan=True)
print(H.shape,mask.sum(),mask.any(1).sum(),mask.all(1).sum(),np.nanmin(H),np.nanmax(H))
np.savez_compressed('cube.npz',coordinates=cells[['lat','lon']].values,species=np.array(keys),layers=['lower','upper'],score=cube.astype('f4'))
cells['n']=mask.sum(1)
cells['upper_share']=np.nansum(H*q,1)/np.where(np.nansum(H,1)>0,np.nansum(H,1),np.nan)
tab=pd.concat([cells,pd.DataFrame(H,columns=keys)],axis=1).drop_duplicates(['parent_row','parent_col'])
print(len(tab),cells.upper_share.describe())
def save(df,name):df.to_csv(name,index=False,float_format='%.9g')
save(tab.drop(columns=['lat','lon']),'parent_scores.csv')
assert pd.concat([cells,pd.DataFrame(H,columns=keys)],axis=1).drop(columns=['lat','lon']).duplicated().sum()==len(cells)-len(tab)
h=pd.read_csv(sys.argv[2])
for forest,d in h[h.species.isin(keys)].groupby('forest'):
 ref=d.set_index('species').H
 assert (abs(pd.DataFrame(H,columns=keys)[ref.index]-ref).fillna(999).max(axis=1)<1e-7).any(),forest
# Restrict evaluation to species also mapped, using out-of-fold q.
from model import evaluate
r=pd.read_csv('capture.csv')
_,ss=evaluate(r[r.key.isin(keys)],'main')
e=pd.DataFrame(ss,columns='forest panel model weight n tv digit_error band_error'.split())
e.to_csv('mapped_test.csv',index=False)
print(e.query("weight=='H' and model=='joint'")[['forest','panel','n']])
print(e.groupby(['weight','model','forest']).tv.mean().groupby(level=[0,1]).mean())

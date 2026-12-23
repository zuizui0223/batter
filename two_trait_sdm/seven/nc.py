"""Factorized spatial product. Requires system libnetcdf and MD2 artifact."""
import ctypes as C,ctypes.util,sys,hashlib
import numpy as np,pandas as pd
import hashlib
def check(path,sha): assert hashlib.sha256(open(path,"rb").read()).hexdigest()==sha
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

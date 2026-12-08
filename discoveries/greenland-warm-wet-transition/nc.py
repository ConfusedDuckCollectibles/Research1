import ctypes as C,numpy as np,sys
from ctypes.util import find_library
lib=C.CDLL(find_library("netcdf") or "libnetcdf.so"); I=C.c_int; R=C.byref
def check(x):
 if x!=0: raise ValueError(x)
class NC:
 def __init__(self,f):
  n=I();check(lib.nc_open(f.encode(),0,R(n)));self.n=n
 def vars(self):
  k=I();check(lib.nc_inq_nvars(self.n,R(k)))
  for v in range(k.value):
   s=C.create_string_buffer(257);check(lib.nc_inq_varname(self.n,v,s));yield s.value.decode()
 def get(self,v):
  x=I();check(lib.nc_inq_varid(self.n,v.encode(),R(x))); k=I(); check(lib.nc_inq_varndims(self.n,x,R(k)))
  dims=(I*k.value)();check(lib.nc_inq_vardimid(self.n,x,dims))
  sh=[]
  for p in dims:
   size=C.c_size_t();check(lib.nc_inq_dimlen(self.n,p,R(size)));sh.append(size.value)
  a=np.empty(sh)
  check(lib.nc_get_var_double(self.n,x,a.ctypes.data_as(C.POINTER(C.c_double))))
  return a
if __name__=='__main__':
 for f in sys.argv[1:]:
  n=NC(f);print(f,[(v,n.get(v).shape,n.get(v).ravel()[:3]) for v in n.vars()])

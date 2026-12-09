from ctypes import *
from ctypes.util import find_library
from pathlib import Path
import numpy as np
L=CDLL(find_library('netcdf'))
def call(name,*argv):
    r=getattr(L,'nc_'+name)(*argv)
    if r:raise RuntimeError(name,r)
class Dataset:
 def __init__(self,p):
    self.id=c_int()
    call('open',str(p).encode(),0,byref(self.id))
    n=c_int(); call('inq_nvars',self.id,byref(n))
    self.vars={}
    for i in range(n.value):
      name=create_string_buffer(257);typ=c_int();rank=c_int(); dims=(c_int*1024)()
      call('inq_var',self.id,i,name,byref(typ),byref(rank),dims,None)
      sh=[]
      for d in dims[:rank.value]:
       v=c_size_t();call('inq_dimlen',self.id,d,byref(v));sh.append(v.value)
      self.vars[name.value.decode()]=(i,tuple(sh))
 def __getitem__(self,v):
    i,sh=self.vars[v]
    a=np.empty(sh,dtype='d')
    call('get_var_double',self.id,i,a.ctypes.data_as(POINTER(c_double)))
    return a
 def close(self):call('close',self.id)
if __name__=='__main__':
 for p in sorted(Path('main_data').glob('*.nc')):
    f=Dataset(p); print(p,f.vars); f.close()

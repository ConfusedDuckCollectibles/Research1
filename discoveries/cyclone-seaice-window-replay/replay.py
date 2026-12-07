import csv, ctypes as c, ctypes.util, sys
from pathlib import Path
import numpy as np
from fetch import YEARS
lib=c.CDLL(ctypes.util.find_library('netcdf'))
lib.nc_strerror.restype=c.c_char_p
def call(name,*args):
 code=getattr(lib,'nc_'+name)(*args)
 if code:raise ValueError(lib.nc_strerror(code).decode())
def read(path,*names):
 n=c.c_int()
 call('open',str(path).encode(),0,c.byref(n))
 try:
  for key in names:
   v=c.c_int()
   call('inq_varid',n,key.encode(),c.byref(v))
   dims=c.c_int()
   call('inq_varndims',n,v,c.byref(dims))
   ids=(c.c_int*dims.value)()
   call('inq_vardimid',n,v,ids)
   shape=[]
   for i in ids:
    count=c.c_size_t()
    call('inq_dimlen',n,i,c.byref(count))
    shape.append(count.value)
   a=np.empty(shape)
   call('get_var_double',n,v,a.ctypes.data_as(c.POINTER(c.c_double)))
   yield np.where(abs(a)>1e30,np.nan,a)
 finally:call('close',n)
def events():
 for hemi,h in enumerate(['nh','sh']):
  base=Path(h+'_data')
  for y in YEARS:
   with (base/f'census/census_{y}.csv').open() as f:
    r=csv.DictReader(f)
    rows=sorted((a['start'][:10],a['finish'][:10],float(a['start_lon']),float(a['start_lat']),float(a['finish_lon']),float(a['finish_lat']),float(a['minimum'])) for a in r)
   ice,box=read(base/f'area/{y}_area.nc','ice_area80','box_area')
   f=base/f'seaice/{y}_seaice.nc'
   try: time=next(read(f,"time"))
   except ValueError: time=None  # Some older files have an anonymous day axis.
   if time is not None: np.testing.assert_array_equal(time[[0,7,10,14,21]],[-7,0,3,7,14])
   try:obs,clim=read(f,'sia_miz2_1000','sia_clim_miz2_1000')
   except ValueError:obs,clim=read(f,'sia_miz2_1000','si_clim')
   if not len(rows)==len(ice)==len(box)==len(obs)==len(clim): print(h,y,len(rows),len(ice),len(box),len(obs),len(clim),file=sys.stderr)
   with np.errstate(invalid='ignore',divide='ignore'): frac=ice/box
   for i,(start,end,lon,lat,_,__,pres) in enumerate(rows):
    if i>=len(frac) or not .2<=frac[i]<=.8:continue
    if i>=len(obs):break
    if pres>[984,957][hemi]:continue
    res=obs[i]-clim[i]
    yield hemi,y,int(start[5:7]),start,end,lat,lon,pres,*((res[[7,10,14,21]]-res[0])/1e6)
if __name__=='__main__':
 with open('events.csv','w',newline='') as f:
  w=csv.writer(f)
  w.writerow('hemi yr month start end lat lon pressure d0 d3 d7 d14'.split())
  w.writerows(events())

from ctypes import CDLL, byref, c_int, POINTER, c_double, c_char_p
from ctypes.util import find_library
from pathlib import Path
from statistics import fmean,pstdev
import sys
from analyze import FILES,read
c=CDLL(find_library("netcdf"))
c.nc_get_var_double.argtypes=[c_int,c_int,POINTER(c_double)]
for label,filename in FILES.items():
    p=Path(sys.argv[1])/filename
    sc_t,sc_r=read(p)
    ident=c_int()
    assert c.nc_open(bytes(p),0,byref(ident))==0
    def var(name):
        idx=c_int()
        assert c.nc_inq_varid(ident,c_char_p(name),byref(idx))==0
        v=(c_double*len(sc_t))()
        assert c.nc_get_var_double(ident,idx,v)==0
        return list(v)
    t,r=var(b"time"),var(b"PREC")
    assert c.nc_close(ident)==0
    assert list(sc_t)==t and list(sc_r)==r
    for a,b in [(t[-1]-40,t[-1]),(20,43.3125)]:
        x=[v for day,v in zip(t,r) if a<=day<=b]
        print(label,a,b,len(x),pstdev(x)/fmean(x))

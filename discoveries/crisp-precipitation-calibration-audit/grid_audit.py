"""Count dry-gated uncertainty intervals in publicly archived CRISP grids."""
import argparse
from collections import Counter
from ctypes import CDLL,c_void_p,c_char_p,c_int,c_size_t,c_double,POINTER,byref,create_string_buffer
from ctypes.util import find_library
from hashlib import file_digest
from datetime import date
import numpy as np

MD5={
    2019:'6689ce4cd7758803e3bc172da9024be8',
    2022:'dd9e2da2b3e3c3b8b00b4ed205190d70',
}

lib=CDLL(find_library("netcdf"))
def bind(name,*args):
    f=getattr(lib,name)
    f.argtypes=args
    f.restype=c_int
    return f

nc_open=bind('nc_open',c_char_p,c_int,POINTER(c_int))
nc_close=bind('nc_close',c_int)
nc_inq_varid=bind('nc_inq_varid',c_int,c_char_p,POINTER(c_int))
nc_inq_varndims=bind('nc_inq_varndims',c_int,c_int,POINTER(c_int))
nc_inq_vardimid=bind('nc_inq_vardimid',c_int,c_int,POINTER(c_int))
nc_inq_dimlen=bind('nc_inq_dimlen',c_int,c_int,POINTER(c_size_t))
nc_get_vara_double=bind('nc_get_vara_double',c_int,c_int,POINTER(c_size_t),POINTER(c_size_t),c_void_p)
nc_get_att_double=bind('nc_get_att_double',c_int,c_int,c_char_p,POINTER(c_double))
def check(r):
    if r: raise RuntimeError(f"NetCDF C error {r}")

def audit(year, filename):
    with open(filename,'rb') as f:
        assert file_digest(f,'md5').hexdigest()==MD5[year]
    ident=c_int()
    check(nc_open(filename.encode(),0,byref(ident)))
    ids={}
    dims={}
    fills={}
    names=('Prob_Rain','Prcp_Best','Prcp_5th','Prcp_95th')
    for name in names:
        v=c_int()
        check(nc_inq_varid(ident,name.encode(),byref(v)))
        ids[name]=v
        n=c_int()
        check(nc_inq_varndims(ident,v,byref(n)))
        assert n.value==3
        a=(c_int*3)()
        check(nc_inq_vardimid(ident,v,a))
        ll=[]
        for i in a:
            d=c_size_t()
            check(nc_inq_dimlen(ident,i,byref(d)))
            ll.append(d.value)
        dims[name]=tuple(ll)
        fill=c_double(np.nan)
        nc_get_att_double(ident,v,b'_FillValue',byref(fill))
        fills[name]=fill.value
    assert len(set(dims.values()))==1
    nt,ny,nx=next(iter(dims.values()))
    assert nt==(date(year+1,1,1)-date(year,1,1)).days
    print(year,'grid shape',nt,ny,nx)
    s=Counter()
    for d in range(0,nt,8):
        n=min(8,nt-d)
        a,b,c,e=(np.empty((n,ny,nx),dtype=np.float64) for _ in names)
        for name,mat in zip(names,(a,b,c,e)):
            check(nc_get_vara_double(ident,ids[name],(c_size_t*3)(d,0,0),
                    (c_size_t*3)(n,ny,nx),mat.ctypes.data))
        valid=np.ones(a.shape,dtype=np.bool_)
        for name,mat in zip(names,(a,b,c,e)):
            valid &= np.isfinite(mat) & (mat!=fills[name])
        p,est,low,high=(w[valid] for w in (a,b,c,e))
        zero=(low==0)&(high==0)
        dry=p<.40
        near=(p>=.30)&dry
        measures={
            'valid':p.size, 'predicted dry':dry.sum(),
            'zero-width [0,0]':zero.sum(), 'dry with [0,0]':(dry&zero).sum(),
            'p from .30 to below .40':near.sum(), 'near .40 but [0,0]':(near&zero).sum(),
            'dry with positive best':(dry&(est>0)).sum(),
            'non-dry with zero best':((~dry)&(est==0)).sum(),
            'violated nonnegative ordering':((low<0)|(low>est)|(est>high)).sum(),
            'wet positive best violating 1.2x upper floor':((est>0)&(high<1.2*est-1e-5*np.maximum(1,est))).sum(),
        }
        s.update({k:int(v) for k,v in measures.items()})
    check(nc_close(ident))
    for k,v in s.items():
        print(f" {k}: {v:,}")
    print(f" fraction with [0,0]: {s['zero-width [0,0]']/s['valid']:.6%}")

def main():
    p=argparse.ArgumentParser()
    p.add_argument('grid2019')
    p.add_argument('grid2022')
    a=p.parse_args()
    audit(2019,a.grid2019)
    audit(2022,a.grid2022)
if __name__=="__main__":main()

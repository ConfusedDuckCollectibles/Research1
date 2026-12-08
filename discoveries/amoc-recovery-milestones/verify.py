"""Check matched warming sensitivity in archived FW01–FW10 runs."""
import ctypes as C
from ctypes.util import find_library
from pathlib import Path
from urllib.request import urlretrieve
import hashlib
import sys
import numpy as np
from scipy.io import netcdf_file
from numpy.lib.stride_tricks import sliding_window_view

root=Path(__file__).resolve().parent
data=Path(sys.argv[1]) if len(sys.argv)>1 else root
lib=C.CDLL(find_library('netcdf') or 'libnetcdf.so')

def ck(ret):
    if ret:
        raise RuntimeError(ret)

def read_nc(path,name):
    a,b,n,k=C.c_int(),C.c_int(),C.c_size_t(),C.c_int()
    ck(lib.nc_open(str(path).encode(),0,C.byref(a)))
    try:
        ck(lib.nc_inq_varid(a,name.encode(),C.byref(b)))
        ck(lib.nc_inq_varndims(a,b,C.byref(k)))
        assert k.value==1
        ck(lib.nc_inq_vardimid(a,b,C.byref(k)))
        ck(lib.nc_inq_dimlen(a,k,C.byref(n)))
        out=(C.c_double*n.value)()
        ck(lib.nc_get_var_double(a,b,out))
        return np.array(out)
    finally:
        ck(lib.nc_close(a))

data.mkdir(parents=True,exist_ok=True)
for line in (root/'inputs.md5').read_text().splitlines():
    expected,name=line.split()
    p=data/name
    if not p.exists():
        urlretrieve('https://zenodo.org/api/records/24529845/files/'+name+'/content',p)
    assert hashlib.md5(p.read_bytes()).hexdigest()==expected, name

def series(i):
    path=data/f'MOC_LAT_FW{i:02}.nc'
    a=read_nc(path,'AMOC')
    assert np.isfinite(a).all()
    if i<=8:
        with netcdf_file(path,'r',mmap=False) as f:
            assert np.array_equal(a,f.variables['AMOC'].data)
    return a

def ma(a,n,mode):
    r=n//2
    z=(sliding_window_view(a,n).mean(-1) if mode==0 else
       np.convolve(a,np.ones(n)/n,mode='valid'))
    return np.r_[np.full(r,np.nan),z,np.full(r,np.nan)]

def cross(a,turn,h,n,held,is_loss,mode):
    z=ma(a,n,mode)
    if is_loss:
        flags=z[:turn]<h
        off=0
    else:
        if not z[turn-1]<h:
            return None
        flags=z[turn:]>h
        off=turn
    if mode==0:
        starts=np.flatnonzero(sliding_window_view(flags,held).all(axis=1))
        return int(starts[0])+off+1 if len(starts) else None
    # Independent counter, with annual index converted to elapsed year.
    tally=0
    for j,on in enumerate(flags):
        tally=tally+1 if on else 0
        if tally==held:
            return j-held+off+2
    return None

pairs=[
    ('GIN fast',1,2,4000,2000,[(0,0),(2000,.4),(4000,0)]),
    ('GIN slow',3,4,4000,2000,[(0,0),(2000,.2),(4000,0)]),
    ('Arctic',5,6,4000,2000,[(0,0),(2000,.4),(4000,0)]),
    ('GIN hold',7,8,2000,1000,[(0,0),(500,.2),(1000,.2),(1500,0),(2000,0)]),
    ('North Atlantic',9,10,20000,10000,[(0,0),(10000,.5),(20000,0)]),
]
for name,x,y,d,turn,knots in pairs:
    a,b=[series(i) for i in (x,y)]
    assert len(a)==len(b)==d
    years=np.arange(1,d+1)
    flux=np.interp(years,*np.asarray(knots).T)
    if name=='GIN slow':
        np.testing.assert_allclose(flux,read_nc(data/'FWF_HUD_FW03_FW04.nc','fwf_HUD'),rtol=1e-6,atol=1e-8)
    print(name, 'first-50 means',*[round(float(z[:50].mean()),3) for z in (a,b)])
    for phase,h,rel in [('loss',.5,True),('loss',4,False),('loss',2,False),
                        ('recovery',8,False),('recovery',12,False),('recovery',.8,True)]:
        vals=[]
        default=None
        for span in [11,31,51,101]:
            for held in [10,25,50]:
                for base in ([20,50,100] if rel else [50]):
                    q=[]
                    for z in [a,b]:
                        h0=h*z[:base].mean() if rel else h
                        u,v=[cross(z,turn,h0,span,held,phase=='loss',mode) for mode in [0,1]]
                        assert u==v
                        q.append(u)
                    if all(x is not None for x in q):
                        vals.append(q[1]-q[0])
                    if (span,held,base)==(31,25,50):
                        default=q
        print(phase,h,'PI/warm',default,'warm minus PI years',
              (min(vals),max(vals)) if vals else None,'n',len(vals))
    mask=(years<=turn)&(flux<=.15+1e-12)
    print('ramp-up mean at flux <=.15 Sv',*[round(float(z[mask].mean()),4) for z in (a,b)])

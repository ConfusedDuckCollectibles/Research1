"""UKESM1.2 r1 annual tas audit. Requires Python, NumPy, and libnetcdf."""
import argparse
import ctypes as ct
from ctypes.util import find_library
import re
from pathlib import Path
import numpy as np

lib = ct.CDLL(find_library("netcdf"))
lib.nc_strerror.restype = ct.c_char_p

def nc_call(name, *args):
    status = getattr(lib, "nc_" + name)(*args)
    if status:
        raise RuntimeError(name + ": " + lib.nc_strerror(status).decode())

def read(path, sample_months):
    f = ct.c_int()
    nc_call("open", str(path).encode(), 0, ct.byref(f))
    def var(name):
        v = ct.c_int()
        nc_call("inq_varid", f, name.encode(), ct.byref(v))
        return v
    def attr(v, name):
        n = ct.c_size_t()
        nc_call("inq_attlen", f, v, name.encode(), ct.byref(n))
        b = ct.create_string_buffer(n.value + 1)
        nc_call("get_att_text", f, v, name.encode(), b)
        return b.value.decode()
    def values(name, limit=None):
        v = var(name)
        ndim = ct.c_int()
        nc_call("inq_varndims", f, v, ct.byref(ndim))
        dims = (ct.c_int * ndim.value)()
        nc_call("inq_vardimid", f, v, dims)
        shape = []
        for d in dims:
            n = ct.c_size_t()
            nc_call("inq_dimlen", f, d, ct.byref(n))
            shape.append(n.value)
        if limit is not None:
            assert shape[0] >= limit
            shape[0] = limit
        data = np.empty(shape, dtype=np.float64)
        n = len(shape)
        nc_call("get_vara_double", f, v, (ct.c_size_t*n)(),
                (ct.c_size_t*n)(*shape), data.ctypes.data_as(ct.POINTER(ct.c_double)))
        return data
    try:
        tv = var("time")
        assert attr(tv, "calendar") == "360_day"
        assert attr(var("tas"), "units") == "K"
        origin = re.fullmatch(r"days since (\d+)-0?1-0?1(?: 00:00:00)?", attr(tv, "units"))
        assert origin, attr(tv, "units")
        time = values("time", sample_months)
        months = int(origin[1])*12 + np.floor(time/30).astype(int)
        assert np.all(time%30 == 15), time[:3]
        tb = values("time_bnds", sample_months)
        assert np.all(tb[:, 1] - tb[:, 0] == 30)
        lat = values("lat_bnds")
        lon = values("lon_bnds")
        assert np.allclose(lon[:,1]-lon[:,0], 360/len(lon))
        tas = values("tas", sample_months)
        assert tas.shape == (sample_months,len(lat),len(lon))
        assert np.min(tas)>150 and np.max(tas)<400
        return months, lat, tas.mean(axis=2)
    finally:
        nc_call("close", f)

BANDS = [(-90, 90), (-90, -45), (-45, 0), (0, 45), (45, 90)]
def weights(lat, band):
    lo, hi = np.maximum(lat[:,0], band[0]), np.minimum(lat[:,1], band[1])
    return np.where(lo < hi, np.sin(np.deg2rad(hi))-np.sin(np.deg2rad(lo)), 0)/2

def slope(y):
    # Algebraically independent check using pairwise differences (all i<j).
    t = np.arange(len(y))
    s1 = 100*np.polyfit(t,y,1)[0]
    i,j = np.triu_indices(len(y),1)
    dt = j-i
    s2 = 100 * np.dot(dt, y[j]-y[i]) / np.dot(dt,dt)
    assert abs(s1-s2)<1e-10
    return s2

def rounded(values):
    return ",".join(f"{x:.6f}" for x in values)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("indir",type=Path)
    p.add_argument("--annual",type=Path,default=Path("annual.csv"))
    a=p.parse_args()
    print("scenario,window,global,south_of_45S,45S_to_equator,equator_to_45N,north_of_45N")
    with a.annual.open("w") as f:
        f.write("scenario,model_year,global_C,south_of_45S_C,45S_to_equator_C,equator_to_45N_C,north_of_45N_C\n")
        for g in (2,3,4,5):
            paths=sorted(a.indir.glob(f"tas_Amon*-gwl{g}p0_r1i1p1f1_gn_*.nc"))
            monthly, all_months, remain = [],[],3000
            for path in paths:
                m=re.search(r"_(\d{4})(\d{2})-(\d{4})(\d{2})\.nc$",path.name)
                y1,m1,y2,m2=map(int,m.groups())
                start, end=12*y1+m1-1,12*y2+m2-1
                n=min(remain,end-start+1)
                months, lat, zonal=read(path,n)
                assert np.array_equal(months,np.arange(start,start+n))
                w=np.stack([weights(lat,b) for b in BANDS])
                assert np.max(np.abs(w[1:].sum(axis=0)-w[0]))<1e-13
                assert abs(w[0].sum()-1)<1e-13
                monthly.append(zonal@(w/w.sum(axis=1,keepdims=True)).T-273.15)
                all_months.extend(months)
                remain-=n
                if remain==0:
                    break
            assert remain==0 and all_months[0]%12==0, (g, remain, all_months[:2], paths)
            assert all_months==list(range(all_months[0],all_months[0]+3000))
            annual=np.concatenate(monthly).reshape(250,12,5).mean(axis=1)
            assert np.max(np.abs(annual[:,0]-annual[:,1:]@w[1:].sum(axis=1)))<1e-10
            for y,row in enumerate(annual,all_months[0]//12):
                f.write(f"{g},{y},"+rounded(row)+"\n")
            for i,j in [(0,250),(0,50),(50,150),(150,250)]:
                s=np.array([slope(v) for v in annual[i:j].T])
                assert abs(s[0]-s[1:]@w[1:].sum(axis=1))<1e-10
                print(f"{g},{i+1}-{j},"+rounded(s))
            dd=annual[-30:].mean(axis=0)-annual[:30].mean(axis=0)
            print(f"{g},last30-minus-first30,"+rounded(dd))
    print("Area fractions:",rounded(w.sum(axis=1)))

if __name__=="__main__":
    main()

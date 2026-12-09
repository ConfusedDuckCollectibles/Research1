"""Greenland event-day mass-balance decomposition from pinned Zenodo v1 inputs."""
import ctypes as ct
from ctypes.util import find_library
from hashlib import md5
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import xml.etree.ElementTree as ET
import sys
import numpy as np

def netcdf(path, keys):
    lib = ct.CDLL(find_library("netcdf"))
    lib.nc_strerror.restype = ct.c_char_p
    def check(method, *args):
        result = getattr(lib, "nc_" + method)(*args)
        if result:
            raise RuntimeError(method, lib.nc_strerror(result))
    f = ct.c_int()
    check("open", str(path).encode(), 0, ct.byref(f))
    try:
        out = {}
        for k in keys:
            v, n = ct.c_int(), ct.c_int()
            check("inq_varid", f, k.encode(), ct.byref(v))
            check("inq_varndims", f, v, ct.byref(n))
            dims = (ct.c_int * n.value)()
            check("inq_vardimid", f, v, dims)
            shape = []
            for d in dims:
                length = ct.c_size_t()
                check("inq_dimlen", f, d, ct.byref(length))
                shape.append(length.value)
            out[k] = np.empty(tuple(shape), dtype=np.float64)
            check("get_var_double", f, v, out[k].ctypes.data_as(ct.POINTER(ct.c_double)))
        return out
    finally:
        check("close", f)

def worksheet(blob):
    ns = {"x": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    keys = ["year", "WWE_positive_SMB", "WWE_negative_SMB", "WDE_total_SMB", "Total_SMB"]
    with ZipFile(BytesIO(blob)) as w:
        s = ["".join(e.itertext()) for e in ET.fromstring(w.read("xl/sharedStrings.xml")).findall("x:si",ns)]
        rows = ET.fromstring(w.read("xl/worksheets/sheet1.xml")).findall(".//x:row",ns)
    vals = []
    for row in rows:
        cols = {}
        for c in row:
            ref = c.attrib["r"]
            name = ref.rstrip("0123456789")
            v = c.findtext("x:v",None,ns)
            if len(name)==1 and name in "ABCDE":
                cols[name] = s[int(v)] if c.get("t")=="s" else v
        if not cols:
            continue
        vals.append([cols[k] for k in "ABCDE"])
    assert vals[0] == keys
    return np.asarray(vals[1:],dtype=float).T

def slope(x,y):
    xc=x-x.mean()
    m=xc@y/(xc@xc)
    assert abs(m-np.polyfit(x,y,1)[0])<1e-11
    return m

def partition(y,c,v,t):
    old=y<=t
    n0,n1=c[old].mean(),c[~old].mean()
    a0,a1=v[old].sum()/c[old].sum(),v[~old].sum()/c[~old].sum()
    frequency=(n1-n0)*(a1+a0)/2
    per_day=(a1-a0)*(n1+n0)/2
    m0,m1=v[old].mean(),v[~old].mean()
    assert abs(frequency+per_day-(m1-m0))<1e-10
    return np.array([m0,m1,n0,n1,a0,a1,frequency,per_day,100*per_day/(m1-m0)])

def main(path):
    blob=Path(path).read_bytes()
    assert md5(blob).hexdigest()=="ce556f9d4f00b7197bf7583771112d53"
    with ZipFile(BytesIO(blob)) as z, TemporaryDirectory() as tmp:
        for f in ("1.nc","2.nc","5.nc"):
            p=Path(tmp)/f
            p.write_bytes(z.read("main_data/"+f))
        a=netcdf(Path(tmp)/"1.nc",["year","annual_WWE","annual_WDE"])
        b=netcdf(Path(tmp)/"2.nc",["year","wwe_matrix","wde_matrix"])
        c=netcdf(Path(tmp)/"5.nc",["year","annual_WWE","annual_WDE"])
        year, wp, wn, dry, total=worksheet(z.read("main_data/4_SMB_extreme_events_results(1).xlsx"))
    assert np.array_equal(year,np.arange(1979,2024))
    assert np.array_equal(year,a["year"]) and np.array_equal(year,b["year"])
    assert np.array_equal(c["year"],np.arange(1979,2025))
    assert np.array_equal(a["annual_WWE"],c["annual_WWE"][:-1])
    wet=wp+wn
    x=wet+dry
    slopes=[slope(year,w) for w in (total,wet,dry,x,total-x)]
    print("trend (Gt/year) total, wet, dry, joint, total minus joint:",fmt(slopes))
    print("joint trend share (%):",fmt([100*slopes[3]/slopes[0]]))
    jack=[]
    for y in year:
        idx=year!=y
        jack.append((100*slope(year[idx],x[idx])/slope(year[idx],total[idx]),int(y)))
    print("leave-one-year-out share (%) minimum and maximum (omitted year):",
          *(f"{value:.6f} ({y})" for value,y in (min(jack),max(jack))))
    print("omitting 2012 (%):",fmt([r for r,y in jack if y==2012]))
    print("type,denominator,split_year,pre_Gt,post_Gt,pre_days,post_days,"
          "pre_Gt_per_day,post_Gt_per_day,frequency_Gt,per_day_Gt,per_day_share_pct")
    for name,t,ref in (("WWE",1997,wet),("WDE",2001,dry)):
        mat=b[name.lower()+"_matrix"]
        assert mat.shape==(45,92) and np.all(np.isfinite(mat))
        v=mat.sum(axis=1)
        assert np.max(np.abs(v-ref))<1e-5
        fig1=a["annual_"+name]
        n=np.count_nonzero(mat,axis=1)
        for label,counts in (("Fig1 event days",fig1),("Fig2 nonzero days",n)):
            assert np.all(counts>=n)
            print(f"{name},{label},{t},"+fmt(partition(year,counts,v,t)))
            shares=[partition(year,counts,v,j)[-1] for j in range(t-3,t+4)]
            print(f"{name} {label} per-day share range (%), split t±3 yr:",fmt([min(shares),max(shares)]))
    print("Fig1 versus Fig5 dry counts on shared years (year:Fig1/Fig5):",
          ", ".join(f"{int(y)}:{int(e)}/{int(f)}" for y,e,f in
                    zip(year,a["annual_WDE"],c["annual_WDE"]) if e!=f))

def fmt(vals):
    return ",".join(f"{v:.6f}" for v in vals)

if __name__ == "__main__":
    main(sys.argv[1])

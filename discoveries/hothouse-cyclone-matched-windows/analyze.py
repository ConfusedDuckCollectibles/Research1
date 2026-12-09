"""Recompute and align cyclogenesis time-series windows; no model rerun."""
import argparse
from pathlib import Path
from hashlib import md5
import tempfile
import zipfile

import numpy as np
from scipy.io import netcdf_file

FILES = {
    "5e-5": "fcor_5e-5_low_fcor.nc",
    "7.5e-5": "fcor_7.5e-5_3s_timestep.nc",
    "1e-4": "fcor_1e-4_fcor=1e-4_3s_timestep_retry.nc",
}
EXPECTED_MD5 = "0e80c5724a766d2fda142a269968fd09"
PREFIX = "Hurricanes_SI/Data/f_sweep_OUT_STAT/"

def read(path):
    with netcdf_file(str(path), mode="r", mmap=True) as ds:
        t = ds.variables["time"][:].astype(np.float64, copy=True)
        p = ds.variables["PREC"][:].astype(np.float64, copy=True)
    assert t.shape == p.shape and t.ndim == 1
    assert np.isfinite(t).all() and np.isfinite(p).all() and np.all(p >= 0)
    assert np.max(abs(np.diff(t) - 1/24)) < 1e-5
    return t, p

def calc(x):
    cv = x.std() / x.mean()
    other = (np.mean(x*x) / np.mean(x)**2 - 1)**0.5
    assert np.isclose(cv, other, atol=1e-12)
    return float(cv)

def interval(t, p, a, b):
    x = p[(t >= a) & (t <= b)]
    return len(x), calc(x)

def analyze(series):
    for f, (t,p) in series.items():
        print(f, len(t), float(t[0]), float(t[-1]), "last40", interval(t,p,t[-1]-40,t[-1]))
    start = max(20, *(float(t[0]) for t,p in series.values()))
    end = min(t[-1] for t,p in series.values())
    print("common post-day-20 support", start, end)
    print("same-calendar early40", {f:interval(t,p,end-40,end) for f,(t,p) in series.items()})
    keys = list(series)
    for title,a,b in [("common",start,end),("common last20",end-20,end)]:
        print(title, {f:interval(t,p,a,b) for f,(t,p) in series.items()})
    for width in (5,10,15,20,30,40):
        starts = np.arange(np.ceil(start), np.floor(end-width) + 1)
        vals = np.array([[interval(*series[f], a, a+width)[1] for f in keys] for a in starts])
        if not len(vals): continue
        print(width,len(vals), 'CV ranges',np.column_stack((vals.min(axis=0),vals.max(axis=0))).tolist(),
              '5e-5/7.5e-5 ratio range', (vals[:,0]/vals[:,1]).min(), (vals[:,0]/vals[:,1]).max(),
              'ordered 5e-5>7.5e-5',np.count_nonzero(vals[:,0]>vals[:,1]),
              'ordered 7.5e-5>1e-4',np.count_nonzero(vals[:,1]>vals[:,2]) if len(keys)>2 else 'n/a')

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("input", type=Path, help="downloaded ZIP or directory of extracted netCDFs")
    parser.add_argument("--pair", action="store_true", help="analyze only the two threshold runs")
    args = parser.parse_args()
    names = list(FILES)[:2] if args.pair else list(FILES)
    if args.input.is_dir():
        series = {f:read(args.input/FILES[f]) for f in names}
    else:
        with args.input.open("rb") as f:
            from hashlib import file_digest
            assert file_digest(f, md5).hexdigest() == EXPECTED_MD5
        with zipfile.ZipFile(args.input) as z, tempfile.TemporaryDirectory() as tmp:
            series = {}
            for f in names:
                p = z.extract(PREFIX+FILES[f], tmp)
                series[f] = read(p)
                Path(p).unlink()
    analyze(series)

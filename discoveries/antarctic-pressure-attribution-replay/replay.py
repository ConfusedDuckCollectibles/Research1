"""Reproduce the Fig. 4 plateau decomposition and vary pressure only."""
import sys
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file
from scipy.optimize import brentq

root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(".")
def read(s,v):
    (fn,)=tuple((root/s).glob(v+".ANN.10yr_*.nc"))
    with netcdf_file(fn,mmap=False) as f:
        return f.variables[v][:].astype("float64"),f.variables["lat"][:]
def fields(s):
    return {v: read(s,v)[0] for v in ("TREFHT","PHIS","PRECT","QREFHT")}
b,w=fields("PIDe2"),fields("12CO2")
la=read("PIDe2","PHIS")[1]
h=b["PHIS"].mean(axis=0)/9.81
plateau=(h>3000)&(la[:,None]<-50)
gs,gweights=np.polynomial.legendre.leggauss(len(la))
assert np.max(abs(gs-np.sin(np.deg2rad(la))))<1e-7
weights=np.broadcast_to(gweights[:,None],h.shape)[plateau]
assert plateau.sum()==49
t0=b["TREFHT"][:,plateau]-273.15
t1=w["TREFHT"][-10:,plateau]-273.15
p0=b["PRECT"][:,plateau].mean(axis=0)*86400*1000
p1=w["PRECT"][-10:,plateau].mean(axis=0)*86400*1000
q0=b["QREFHT"][:,plateau].mean(axis=0)
def es(t, ice=False):
    liquid=6.1094*np.exp(17.625*t/(t+243.04))
    if not ice:return liquid
    return np.where(t<0,6.112*np.exp(22.46*t/(t+272.62)),liquid)
delta=np.average(p1-p0,weights=weights)
def partition(hpa,ice=False):
    def sat(t):
        e=es(t,ice)
        return (0.622*e/(hpa-e)).mean(axis=0)
    thermo=np.average(p0*(sat(t1)-sat(t0))/q0,weights=weights)
    return thermo/delta
z=h[plateau]
standard=1013.25*(1-2.25577e-5*z)**5.25588
print("Cells",len(z),"minimum/maximum elevations",z.min(),z.max())
print("Published window precipitation change (mm/day)",delta)
print("pressure choice | thermodynamic share | residual share")
for label,hpa,ice in [
    ("1000 hPa, published",1000,False),
    ("750 hPa",750,False),("700 hPa",700,False),("680 hPa",680,False),
    ("650 hPa",650,False),("620 hPa",620,False),("600 hPa",600,False),
    ("standard-height",standard,False),
    ("240 K illustrative column",1013.25*np.exp(-9.81*z/(287.05*240)),False),
    ("1000 hPa, ice saturation below freezing",1000,True),
    ("standard-height, ice saturation below freezing",standard,True),
]:
    x=partition(hpa,ice)
    print(f"{label} | {x:.3%} | {1-x:.3%}")
print("Uniform pressure with zero residual (hPa):",brentq(lambda x:partition(x)-1,500,1000))
assert abs(partition(1000)-.6175200)<1e-6
assert abs(partition(standard)-.89877)<1e-5
assert abs(partition(650)-.95035586)<1e-6

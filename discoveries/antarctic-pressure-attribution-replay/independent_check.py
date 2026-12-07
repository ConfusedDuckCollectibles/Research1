"""Independent cell-wise accumulation and latitude weights for key rows."""
from pathlib import Path
import sys,math,numpy as np
from scipy.io import netcdf_file
from scipy.special import eval_legendre
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(".")
def read(group, var):
    with netcdf_file(next((root/group).glob(var+".ANN.10yr*")),mmap=False) as f:
        return f.variables[var][:].astype("float64"),f.variables["lat"][:]
z,lat=read("PIDe2","PHIS")
p0,_=read("PIDe2","PRECT");p1,_=read("12CO2","PRECT")
t0,_=read("PIDe2","TREFHT");t1,_=read("12CO2","TREFHT")
q0,_=read("PIDe2","QREFHT")
def avg(x):return math.fsum(x)/len(x)
def qs(t,hpa):
    a=t-273.15
    e=6.1094*math.exp(17.625*a/(a+243.04))
    return 0.622/(hpa/e-1)
num=[[],[],[]]; den=[]; n=0
for j,a in enumerate(lat):
    if a>=-50:continue
    x=math.sin(math.radians(a))
    l=len(lat)
    derivative=l*eval_legendre(l-1,x)/(1-x*x)
    gw=2/((1-x*x)*derivative**2)
    for k in range(z.shape[2]):
        height=avg(z[:,j,k])/9.81
        if height<=3000:continue
        n+=1
        p=avg(p0[:,j,k])
        v=avg(q0[:,j,k])
        den.append((avg(p1[-10:,j,k])-p)*gw)
        for dest,hpa in zip(num,(1000,650,1013.25*(1-2.25577e-5*height)**5.25588)):
            diff=avg([qs(t,hpa) for t in t1[-10:,j,k]])-avg([qs(t,hpa) for t in t0[:,j,k]])
            dest.append(gw*p*diff/v)
result=[math.fsum(x)/math.fsum(den) for x in num]
assert n==49
for a,b in zip(result,(0.6175200149591019,0.9503558554268628,0.89877)):
    assert abs(a-b)<1e-5
print("Published, 650 hPa, standard-height thermal shares:",result)

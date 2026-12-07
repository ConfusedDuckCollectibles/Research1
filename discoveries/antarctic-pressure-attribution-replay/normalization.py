import sys
from scipy.io import netcdf_file
import numpy as np
from numpy.polynomial.legendre import leggauss
from glob import glob
def load(d,v,key=None):
    (fn,)=glob(f"{d}/{v}.*")
    with netcdf_file(fn,mmap=False) as f:
        return f.variables[key or v].data.astype(float)
args=['PIDe2',sys.argv[1] if len(sys.argv)>1 else '12CO2']
P,Q,T,H=([load(d,v) for d in args] for v in ['PRECT','QREFHT','TREFHT','PHIS'])
lat=load(args[0],'TREFHT','lat')
nodes,w=leggauss(48)
assert abs(nodes-np.sin(np.deg2rad(lat))).max()<1e-12
T0,T1=T
z=H[0].mean(0)/9.81
p0=P[0].mean(0); q0=Q[0].mean(0)
def ves(t):
    c=t-273.15
    return 6.1094*np.exp(17.625*c/(c+243.04))
def qs(t,p=1000,ice=False,exactq=False):
    e=np.exp(9.550426-5723.265/t+3.53068*np.log(t)-.00728332*t)/100 if ice else ves(t)
    return .622*e/(p-(.378 if exactq else 1)*e)
def last(a,n): return a[-n:].mean(0)
for elev in [2500,3000,3250]:
 for n in [10,25,100]:
    m=(z>elev)&(lat[:,None]<-50)
    we=w[:,None]*m
    def total(a):return float((a*we).sum())
    obs=last(P[1],n)-p0
    terms=[]
    for name,left,right,anchor in [
        ('archive',qs(T0),qs(T1),q0),
        ('liquid_RH',qs(T0),qs(T1),qs(T0).mean(0)),
        ('ice_RH',qs(T0,ice=True),qs(T1,ice=True),qs(T0,ice=True).mean(0)),
        ('ice_calibrated_650hPa',qs(T0,650,True,True),qs(T1,650,True,True),qs(T0,650,True,True).mean(0)),
        ('model_humidity',Q[0],Q[1],q0),
    ]:
        term=p0/anchor*(last(right,n)-left.mean(0))
        terms.append(f"{name}={100*total(term)/total(obs):.3f}")
    assert m.any() and total(obs) > 0
    m0=p0/q0; p1=last(P[1],n); q1=last(Q[1],n); m1=p1/q1
    hum=total(.5*(m0+m1)*(q1-q0)); eff=total(.5*(q0+q1)*(m1-m0))
    assert np.isclose(hum+eff,total(obs),rtol=1e-13,atol=0)
    terms.append(f"symmetric_model_humidity={100*hum/total(obs):.3f}")
    print(elev,n,m.sum(),f"inc={100*total(obs)/total(p0):.3f}",*terms)
m=(z>3000)&(lat[:,None]<-50)
r=q0/qs(T0).mean(0)
print('relative reference factor quantiles',np.quantile(r[m],[0,.25,.5,.75,1]))

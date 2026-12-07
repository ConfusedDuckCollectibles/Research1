"""Scalar check of the paper replay and principal sensitivity, no imports from mechanism.py."""
from scipy.io import netcdf_file
from scipy.special import roots_legendre
from math import exp, fsum
from statistics import fmean
from pathlib import Path

def read(case, var):
    with netcdf_file(next(Path(case).glob(var+'.ANN*')),mmap=False) as f:
        return f.variables[var].data.copy(),f.variables['lat'].data.copy()

cases = 'PIDe2', '12CO2'
p, q, t, h = ([read(c,k)[0] for c in cases] for k in ('PRECT','QREFHT','TREFHT','PHIS'))
_,lat=read(cases[0],'PHIS')
_,weights=roots_legendre(len(lat))
def cc(T):
    C=float(T)-273.15
    e=6.1094*exp(17.625*C/(C+243.04))
    return .622*e/(1000-e)
out=[]
for j,latitude in enumerate(lat):
    if latitude >= -50:continue
    for i in range(h[0].shape[-1]):
        if fmean(h[0][:,j,i])/9.81 <= 3000:continue
        p0=fmean(p[0][:,j,i]); p1=fmean(p[1][-10:,j,i])
        q0=fmean(q[0][:,j,i]); q1=fmean(q[1][-10:,j,i])
        ts0=fmean(map(cc,t[0][:,j,i])); ts1=fmean(map(cc,t[1][-10:,j,i]))
        u0,u1=p0/q0,p1/q1
        row=(p1-p0,p0*(ts1-ts0)/q0,p0*(ts1-ts0)/ts0,p0*(q1-q0)/q0,(u0+u1)*(q1-q0)/2,(q0+q1)*(u1-u0)/2)
        out.append(tuple(weights[j]*x for x in row))
totals=list(map(fsum,zip(*out)))
assert len(out)==49
ratios=[100*x/totals[0] for x in totals[1:]]
assert 61.74<ratios[0]<61.77 and 197.37<ratios[1]<197.41 and 124.62<ratios[2]<124.66
assert abs(ratios[3]+ratios[4]-100)<1e-8
print('49 cells; published, reference-normalized, modeled humidity, symmetric humidity, symmetric efficiency:')
print(' '.join(f'{v:.6f}' for v in ratios))

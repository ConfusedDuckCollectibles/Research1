"""Catalog method, scenario sensitivity, and public timing checks."""
from math import hypot, pi, sqrt
from pathlib import Path
import csv
import numpy as np

root=Path(__file__).parent
def read(name):
    with (root/name).open() as f: return list(csv.DictReader(f))

r,=read('rvs-main.csv')
assert r['source_id']=='2432763248476007296' and int(r['rv_single_method_used'])==2
G=float(r['external_apparent_grvs']); N=int(r['rv_nb_transits'])
raw,err=map(float,(r['raw_rad_vel_single_error'],r['radial_velocity_single_error']))
assert 13<G<14 and abs(hypot(raw,.112)*1.3-err)<1e-5
print(f"ESA Gaia DR4: {N} transits, method 2, external apparent Grvs {G:.6f}, raw CCF uncertainty {raw:.6f}, calibrated uncertainty {err:.6f} km/s")
invalid_inversion=sqrt(2*N/pi*(err**2-.11**2))
print(f"Method-1 inversion applied to this method-2 row would return {invalid_inversion:.3f} km/s, K={sqrt(2)*invalid_inversion:.3f} km/s; neither is a valid bound")
rho=89.82
print(f"Longest tabulated orbit: 2.068 AU -> {2.068/rho*1000:.3f} mas at {rho} pc; innermost direct contrast radius: 118 mas -> {rho*.118:.3f} AU in projection")
q=1; f=1
assert q/(1+q)-f/(1+f)==0

p={x['scenario']:float(x['prob_mean']) for x in read('triceratops_scenarios_DR4_LSF.csv')}
assert len(p)==18 and abs(sum(p.values())-1)<3e-6
p={k:x/sum(p.values()) for k,x in p.items()}
target=sum(p[k] for k in ['TP','PTP','DTP'])
any_planet=sum(p[k] for k in ['TP','PTP','DTP','STP','BTP','NTP'])
s,fpp=p['STP'],1-target
threshold=.015
factor=1+(threshold-fpp)/(s*(1-threshold))
def reweight(k):
    return (fpp+(k-1)*s)/(1+(k-1)*s)
assert fpp<threshold and abs(reweight(factor)-threshold)<1e-14
print(f"Target planet {100*target:.5f}%; any host {100*any_planet:.5f}%; FPP {100*fpp:.5f}%; bound-secondary planet {100*s:.5f}% ({100*s/fpp:.3f}% of FPP)")
print(f"Bound-secondary weight factor to reach the 1.5% FPP cutoff: {factor:.6f}; doubling would give FPP {100*reweight(2):.5f}%")

P,T0=0.71344772,2829.667388
def fit(epoch,tc,err,d):
    y=(tc-T0-P*epoch)*86400
    x=(epoch-np.mean(epoch))/1000
    A=np.vander(x,d+1,increasing=True)
    A0=A/err[:,None]; y0=y/err
    z=np.linalg.lstsq(A0,y0,rcond=None)[0]
    cov=np.linalg.inv(A0.T@A0)
    assert np.allclose(z,cov@A0.T@y0,atol=1e-8)
    res=y-A@z; xi=(res/err)@(res/err)
    return z,cov,np.mean(res**2)**.5/60,xi+(d+1)*np.log(len(y)),xi/(len(y)-d-1)

x=read('ttv_catalog.csv')
E=np.array([float(r['epoch']) for r in x])
y=np.array([float(r['tc_obs_btjd']) for r in x])
e=np.array([float(r['tc_err_d'])*86400 for r in x])
assert len(E)==30 and {int(r['sector']) for r in x}=={2,29,42,69,70}
z,cov,rms,bic,red=fit(E,y,e,1)
w,Q,r2,bic2,red2=fit(E,y,e,2)
fac=2*365.25*1000/(P*1e6)
print(f"Archived timings: {len(E)} rows, no sector 92, {(max(y)-min(y))/365.25:.3f} years; linear P={P+z[1]/86400/1000:.9f} d; RMS {rms:.3f} min")
print(f"Quadratic period derivative {w[2]*fac:+.2f} ± {sqrt(Q[2,2])*fac:.2f} ms/year; linear-minus-quadratic BIC {bic-bic2:+.3f}")

x=read('sectors.csv')
y=np.array([float(r['btjd']) for r in x])
e=np.array([float(r['sigma_days'])*86400 for r in x])
E=np.rint((y-T0)/P)
z,cov,rms,bic,red=fit(E,y,e,1)
print(f"Published six sector-binned timings: {round(max(E)-min(E))} cycles; linear P={P+z[1]/86400/1000:.9f} d; RMS {rms:.3f} min; reduced chi-square {red:.3f}")

"""Reproducible Fentale time-integration and correlated-error sensitivity."""
import csv
from datetime import datetime
import io
import sys
from zipfile import ZipFile
import numpy as np
from scipy.integrate import trapezoid
from scipy.interpolate import make_smoothing_spline
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import minimize_scalar

def load(z, gas):
    with io.TextIOWrapper(z.open(f'Gas/EmissionRates-{gas}.csv'), encoding='utf-8-sig') as f:
        return [(datetime.strptime(t,'%d/%m/%Y %H:%M'),
                 float(y.replace(',','').rstrip('*')),
                 float(s.replace(',','')),group)
                for t,y,s,group in csv.reader(f) if t and t[0].isdigit()]

def arrays(rows):
    t=np.array([(r[0]-rows[0][0]).total_seconds()/3600 for r in rows])
    return t, np.array([r[1] for r in rows]), np.array([r[2] for r in rows])

def day_invariant_gcv(x,y):
    # At the data knots, a natural cubic spline has penalty matrix Q R^-1 Q^T.
    # A singular value decomposition of L^-1 Q^T (R=L L^T) separates the
    # affine null space from the roughness directions without subtracting
    # almost equal traces near lambda=0.
    n=len(x); h=np.diff(x); Q=np.zeros((n,n-2)); i=np.arange(n-2)
    Q[i,i]=1/h[:-1]; Q[i+1,i]=-(1/h[:-1]+1/h[1:]); Q[i+2,i]=1/h[1:]
    R=np.diag((h[:-1]+h[1:])/3); j=i[:-1]
    R[j,j+1]=R[j+1,j]=h[1:-1]/6
    A=solve_triangular(cholesky(R,lower=True),Q.T,lower=True)
    _,s,vt=np.linalg.svd(A,full_matrices=False)
    eig=s*s
    p=vt@y
    def gcv(loglam):
        v=np.exp(loglam)*eig;w=v/(1+v)
        return n*np.sum((w*p)**2)/np.sum(w)**2
    grid=np.linspace(-45,45,901)
    i=int(np.argmin([gcv(a) for a in grid])); assert 0<i<len(grid)-1
    opt=minimize_scalar(gcv,bounds=(grid[i-1],grid[i+1]),method='bounded')
    assert opt.success
    return np.exp(opt.x),opt.fun

def output(label,whole,first):
    total=0.5+whole/1000
    early=0.5+first/1000
    print(f'{label}: {total:.4f} kt total, {early:.4f} kt before day 31 ({100*early/total:.3f}%)')

def trap_pair(t,y):
    u=31*24
    t0=np.r_[t[t<u],u]
    return trapezoid(y,t),trapezoid(np.interp(t0,t,y),t0)

with ZipFile(sys.argv[1]) as z:
    methane=load(z,'Methane')
    co2=load(z,'CO2')
t,y,s=arrays(methane)
groups=np.array([r[-1] for r in methane])
assert len(t)==27 and len(co2)==3 and np.all(np.diff(t)>0)
for scale,tag in ((1,'hours'),(24,'days')):
    x=t/scale
    auto=make_smoothing_spline(x,y)
    output(f'Default GCV in {tag}',scale*auto.integrate(0,x[-1]),scale*auto.integrate(0,31*24/scale))
    lam,g=day_invariant_gcv(x,y)
    opt=make_smoothing_spline(x,y,lam=lam)
    output(f'Expanded GCV in {tag}',scale*opt.integrate(0,x[-1]),scale*opt.integrate(0,31*24/scale))
    print(f'  lambda={lam:.6g}; GCV={g:.8f}')
    if scale==1:
        hourly=opt(t)
        lhour=lam
    else:
        assert np.max(abs(opt(x)-hourly))<2e-5
        assert abs(lhour/(24**3*lam)-1)<2e-6
        w=24*make_smoothing_spline(x,np.eye(len(x)),lam=lam).integrate(0,x[-1])
        assert abs(w@y-24*opt.integrate(0,x[-1]))<1e-6

output('Piecewise-linear archived estimates',*trap_pair(t,y))
# Supplementary Table S3; use alternate TROPOMI retrievals where tabulated
# and omit the Feb 19 plume not detected by that method (not set to zero).
alt={(1,19):126,(1,22):76,(1,23):92,(1,28):52,(2,8):34,(2,20):26}
new=[]
for a,b,c,g in methane:
    if g=='TROPOMI' and (a.month,a.day)==(2,19): continue
    new.append((a,alt[(a.month,a.day)] if g=='TROPOMI' else b,c,g))
t2,y2,_=arrays(new)
output('Piecewise-linear alternate TROPOMI retrievals',*trap_pair(t2,y2))

q=w*s/1000
ind=q@q
group=sum(sum(q[groups==g])**2 for g in np.unique(groups))
for rho in (0,.25,.5,1):
    sd=np.sqrt((1-rho)*ind+rho*group)
    print(f'Methane fixed-curve SD at within-instrument correlation {rho:g}: {sd:.4f} kt')
rng=np.random.default_rng(11293)
independent=rng.standard_normal((30000,len(q)))@q
shared=rng.standard_normal((30000,3))@np.array([sum(q[groups==g]) for g in np.unique(groups)])
assert abs(independent.std()-np.sqrt(ind))<.10
assert abs(shared.std()-np.sqrt(group))<.20

tc,yc,sc=arrays(co2);h=np.diff(tc)
wc=np.array([h[0]/2,h.sum()/2,h[1]/2])
print(f'CO2 piecewise-linear replay {wc@yc/1e6:.4f} Mt, SD independent {np.linalg.norm(wc*sc)/1e6:.4f} Mt, fully common {sum(wc*sc)/1e6:.4f} Mt')

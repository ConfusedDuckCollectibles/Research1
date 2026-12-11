#!/usr/bin/env python3
import numpy as np
from scipy.special import roots_genlaguerre, roots_legendre, exp1
from scipy.integrate import quad
import sys
# Pinned notebook cells 4/5/7/17/35 and paper eqs. 17/22/34-36.
p,gamma,v0,k,beta = .28,2.18,.31*2.15058,95.0936,.75
N=4*(gamma-1)/(gamma-2)-1
LN,LW=roots_genlaguerre(96,1)
GL,GW=roots_legendre(64)
u=np.exp(GL+1)
GW=GW*N*np.exp(-N*(GL+1))
EN,EW=roots_genlaguerre(96,3)
TH,TW=roots_legendre(100)
def f(x,model):
    r=np.asarray(x)**-2
    return np.exp(-r)*(1 if model=='fermion' else r*(1+r))
def sigma(V,s=5,w=100):
    V=np.asarray(V)
    if V.size>20000:
        return np.concatenate([sigma(v,s,w) for v in np.array_split(V,(V.size+19999)//20000)])
    a=(w/(1.28*V))**2
    return s*np.sum(LW/(1+LN/a[...,None])**2,axis=-1)
def sigma_double(V,s=5,w=100):
    # Thermal average directly in scattering angle and relative velocity.
    t = (1.28*V/w)**2 * EN[:,None]
    return s*.125*np.sum(EW*np.sum(TW*(1-TH**2)/(1+t*(1-TH)/2)**2,axis=1))
def fast(V,d,loss,model,s=5.,w=100.):
    V=np.asarray(V)
    if V.size>20000:
        return np.concatenate([fast(v,d,loss,model,s,w) for v in np.array_split(V,(V.size+19999)//20000)])
    A=k*d/(beta*sigma(V,s,w))
    B=v0*V/loss
    return (1+A*f(B,model))**(-p)*np.sum(GW/(1+A[...,None]*f(B[...,None]*u,model)),axis=-1)
def literal(V,d,loss,model,s=5.,w=100.):
    a=(w/(1.28*V))**2
    cross=s*a*a*((1+a)*np.exp(a)*exp1(a)-1)
    assert abs(cross/sigma_double(V,s,w)-1)<1e-8
    A=k*d/(beta*cross)
    B=v0*V/loss
    return N*(1+A*f(B,model))**(-p)*quad(lambda v: v**(-N-1)/(1+A*f(B*v,model)),1,np.inf,epsabs=1e-12)[0]
PARAMS=[(.045,20.,'fel',5.,100.),(.07,27.5,'fel',5.,100.),(.045,20.,'fermion',5.,100.),(.12,5.,'fermion',70.,50.)]
for row in PARAMS:
  print('parameters',row)
  for v_present,v_earlier in [(12.,20.),(30.,45.),(40.,60.),(50.,75.)]:
    xi = fast(np.array([v_present,v_earlier]),*row)
    chk = np.array([literal(v,*row) for v in (v_present,v_earlier)])
    np.testing.assert_allclose(xi,chk,rtol=2e-6)
    print(f'{v_present:3g} {v_earlier:3g} sigma_ratio={sigma(v_present,*row[-2:])/sigma(v_earlier,*row[-2:]):.6f} xi={xi[0]:.6f} {xi[1]:.6f} earlier_over_now={xi[1]/xi[0]:.6f}')
for name in sys.argv[1:]:
 z=np.load(name)
 vacc,vnow,weight,M,clock=[z[k] for k in ('vacc','vnow','wt','M','clock')]
 valid=(weight>0)&(M>=1e7)&(M<1e11)&(vacc>0)&(vnow>0)
 print(name)
 for d,loss,model,s,w in PARAMS[:3]:
    a,b=fast(vacc,d,loss,model,s,w),fast(vnow,d,loss,model,s,w)
    # Published approximation for the elastic collapse clock, held fixed.
    # Keep both endpoint cross-section ratios within the calibration grid.
    crossA,crossB=d/(beta*sigma(vacc,s,w)),d/(beta*sigma(vnow,s,w))
    regime=(crossA<=.5)&(crossB<=.5)&(crossA>=.005/3)&(crossB>=.005/3)&(loss/(2.15058*vacc)<=1.5)&(loss/(2.15058*vnow)<=1.5)
    print('model',d,loss,model)
    for low,high in zip(10.**np.arange(7,11),10.**np.arange(8,12)):
       base=valid&(M>=low)&(M<high)
       keep=base&regime
       v=weight[keep]; norm=v.sum()
       if norm<=0: continue
       wmean=lambda y:float(v@y[keep])/norm
       z0,za=wmean(clock>b),wmean(clock>a)
       sliced_a=wmean((clock>b)&(clock<=a)); sliced_b=wmean((clock>a)&(clock<=b))
       assert abs(z0-za-sliced_a+sliced_b)<1e-12
       print(f'{low:g} {high:g} n={keep.sum()} coverage={norm/weight[base].sum():.6f} stripped={wmean(vnow<vacc):.6f} '
             f'now_stronger={wmean((vnow<vacc)&(b<a)):.6f} now={z0:.9f} earlier={za:.9f} '
             f'now_only={sliced_a:.9f} earlier_only={sliced_b:.9f}')

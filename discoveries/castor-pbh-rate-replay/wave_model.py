"""Illustrative point-source UV weights, geometry, and quadrature."""
import numpy as np
from scipy.special import roots_legendre
from scipy.constants import G,c,parsec,hbar,electron_volt
from pathlib import Path
from math import pi,sqrt
import mpmath as mp

MS=1.98840987e30
DS=1000*parsec
M=3.5e-12*MS
S_YEAR=365.25*86400
V0=240000.
T_BIN=10.
SOURCE_B=.5
LAMBDA=SOURCE_B*T_BIN

def rule(n,a,b):
    x,w=roots_legendre(n)
    return (a+b)/2+(b-a)/2*x,(b-a)/2*w

def waves(mode):
    cache=Path('mu-'+mode+'.npz')
    if cache.exists():
        d=np.load(cache);return d['u'],d['magnification']
    if mode=='hard':E,wt=np.array([8.3]),np.array([1.])
    else:
        E,wt=rule(8,4.1,8.3)
        # Bracket two illustrative within-band photon weights. No instrument URL
        # table was provided in the forecast; do not assert a detector spectrum.
        wt=wt*(E if mode=='rj' else 1)
        wt/=wt.sum()
    grid=np.r_[np.linspace(0,6,1001),np.linspace(6.01,12,400),
               np.linspace(12.02,28,550)]
    result=np.zeros(len(grid));mp.mp.dps=28
    w=4*G*M*E*electron_volt/hbar/c**3
    for f,g in zip(w,wt):
        a=mp.mpc(0,float(f)/2)
        pref=pi*f/(-np.expm1(-pi*f))
        result+=g*pref*np.array([float(abs(mp.hyp1f1(a,1,a*float(y*y)))**2) for y in grid])
    np.savez(cache,u=grid,magnification=result)
    return grid,result

def density(x,side):
    r=8.33 + side*x  # 1 kpc; side=-1 is toward Galactic centre
    val=6.2e10/(4*pi*3.86**3)*np.exp(-(r/3.86)**.91)
    return val*MS/(1e3*parsec)**3


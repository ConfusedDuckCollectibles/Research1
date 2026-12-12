#!/usr/bin/env python3
"""One-dimensional information-growth diagnostics; not a population reanalysis."""
import json
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.stats import gaussian_kde, norm
from scipy.integrate import trapezoid
from lens_floor import quantiles
import sys

def arr(f):return np.loadtxt(f,delimiter=',',skiprows=1).T
def relative(x):return x/np.max(x)
def sample_curve(path):
    f=json.load(open(path));b=np.asarray(f['posterior']['content']['H0'])
    assert b.ndim==1 and len(b)>1000
    return b
def lenspost(k):
    xx,pp=arr(k)
    return PchipInterpolator(xx,pp,extrapolate=False)
def widths(x,d):
    q=quantiles(x,d)
    return q,100*(q[2]-q[0])/(2*q[1])
def run(k='lens-marg7.csv',hbound=(52,115),bright_rescale=.993,kde=.9):
    g=np.linspace(*hbound,850)
    h,p=arr('figure-gw.csv')
    gw=relative(np.maximum(0,PchipInterpolator(h,p)(g)))
    rec=widths(g,gw)
    assert np.max(np.abs(rec[0]-np.array([66.12,74.12,86.97])))<.5
    print('panel reconstruction',rec)
    d=json.load(open('GW170817_H0_posterior.json'));b=relative(np.maximum(0,PchipInterpolator(d['prior'],d['posterior'])(g*bright_rescale)))
    assert min(gw)>0 and min(b)>0
    u=sample_curve('icarogw_mltp_spectral.json')
    print('LVK public spectral percentiles',np.quantile(u,[.16,.5,.84]),'bright grid central quantiles',quantiles(d['prior'],d['posterior']))
    est=gaussian_kde(u,bw_method=lambda x:kde*x.scotts_factor())
    s=relative(est(g));t=relative(gw/b)
    lam=np.linspace(.42,1.62,1001)
    k1=lenspost(k)
    # Scale-invariant part of the time-delay likelihood across (H, lambda).
    Hmed=75.82
    raw=np.nan_to_num(k1(lam[:,None]/g[None,:]*Hmed),nan=0.)
    raw[(lam<.5)|(lam>1.5)]=0
    raw[np.where(raw<0)]=0.
    def metrics(d):
        j=raw*d[None,:]
        return (widths(g,trapezoid(j,lam,axis=0)),widths(lam,trapezoid(j,g,axis=1)))
    print('present joint figure×lens',metrics(gw))
    for n in (8,12,16):
        print('effective copies',n,'all shrink',metrics(gw**n),'bright fixed, Fig. 2',metrics(b*t**n),'bright fixed, LVK',metrics(b*s**n))
if __name__=='__main__':
    run(sys.argv[1] if len(sys.argv)>1 else 'lens-marg7.csv')

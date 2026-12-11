#!/usr/bin/env python3
"""Approximate wavelength Fisher check using independent SB2 chunks."""
import csv
import numpy as np
from math import log,sqrt

z=list(csv.DictReader(open('fig8.csv')))
lam0,om,rad=121.567,.315,9.2e-5
ol=1-om-rad
K=29979245800*67.4/3.08567758149137e19*31557600
for method in ('pixel','model'):
    a=[q for q in z if q['method']==method]
    assert len(a)==10
    wl=np.array([float(q['wavelength_nm']) for q in a])
    x=np.log(wl/lam0)
    s=K*(1-np.sqrt(om*np.exp(x)+rad*np.exp(2*x)+ol*np.exp(-2*x)))
    H=np.array([np.ones(x.size),x-x.mean()]).T
    for key in ('width_top_panel_m_s','width_middle_panel_m_s'):
        sigma=np.array([float(q[key]) for q in a])
        w=sigma**-2
        rig=1/sqrt(w.sum())
        amps=[sqrt(np.sum(w*s*s))]
        for B in (H[:,:1],H):
            r=s-B@np.linalg.solve(B.T@(w[:,None]*B),B.T@(w*s))
            assert np.max(abs(B.T@(w*r)))<1e-13
            amps.append(sqrt(np.sum(w*r*r)))
        print(f'{method} {key}: rigid precision {rig:.4f} m/s; '
              f'fraction left, offset {amps[1]/amps[0]:.7f}; offset+tilt {amps[2]/amps[0]:.7f}')

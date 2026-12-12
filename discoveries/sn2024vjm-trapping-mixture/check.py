"""Upper bounds on low-trapping luminosity from three SN 2024vjm summaries.

Usage: python check.py /path/to/bolometric_lightcurve_faraway_60565.58.txt
Requires NumPy. Outputs deterministic bounds; no optimization library needed.
"""
import argparse
import math
import numpy as np

T_0 = 60565.58
T_LATE = 60766.3396 - T_0
L_LATE = 1.45e39

def nickel(t, s):
    Ni, Co = np.exp(-t/8.76), np.exp(-t/111.4)
    return (6.54*Ni + 1.38*Co) * (-np.expm1(-(s/t)**2)) + .0464*(Co-Ni)

def positron_energy(T):
    def f(h):
        return h*h*(-math.expm1(-T/h) - T/h*math.exp(-T/h))
    return .0464*(f(111.4)-f(8.76))

def endpoint_bounds(end, time_cells=8192):
    t = np.linspace(0, end, time_cells+1)
    w = np.diff(t**2)/2
    r = t[1:]
    g = 6.54*np.exp(-r/8.76)+1.38*np.exp(-r/111.4)
    out = np.empty(len(endpoints))
    for i in range(0,len(endpoints),64):
        s = endpoints[i:i+64,None]
        out[i:i+64] = ((-np.expm1(-(s/r)**2)) * (w*g)).sum(axis=1) + positron_energy(end)
    return out

def certificate(T, X, Y, a, b, dx, dy):
    # Monotone in s: t*Q_s(t), Q_s(T), and Q_s(T_LATE).
    # Replace each interval by lower coordinate bounds to certify the affine majorant.
    A = endpoint_bounds(T)[:-1]/(1000*nickel(T,endpoints[1:]))
    B = nickel(T_LATE,endpoints[:-1])/nickel(T,endpoints[1:])
    lo = (endpoints[1:]<=45)
    # The point at exactly 45 lies in the left closed cell.
    c_required = np.max(lo - a*A - b*B)
    c = math.ceil((c_required+1e-8)*1e5)/1e5
    assert np.min(a*A+b*B+c-lo)>1e-8
    return (a,b,c,c+a*X*(1+dx)+b*Y*(1+dy))

endpoints = np.r_[np.arange(0,45001,dtype=float)/100,np.inf]

if __name__ == '__main__':
    p=argparse.ArgumentParser()
    p.add_argument('curve')
    data=np.loadtxt(p.parse_args().curve)
    t=data[:,0]-T_0
    T=t[-1]
    assert abs(T-56)<1e-9 and abs(t[0])<1e-9
    X = np.trapezoid(t*data[:,1],x=t)/(1000*data[-1,1])
    Y = L_LATE/data[-1,1]
    print(f'day {T:.2f}, early weighted ratio/1000 {X:.10f}, late ratio {Y:.10f}')
    for a,b,dx,dy in ((.898,17.22,0,0),(.794,7.74,.05,.10),(.794,7.74,.10,.20)):
        a,b,c,hi=certificate(T,X,Y,a,b,dx,dy)
        print(f'ratio allowances {dx:.0%}, {dy:.0%}: upper {hi:.6%}, certificate {(a,b,c)}')

"""Reproduce a narrow thermal-H flux comparison from archived EMUS values."""
import csv
from datetime import datetime
from math import exp, fsum, log, pi, sqrt
from pathlib import Path

D = 86400
YEAR = 365.25*D
MH = 1.6735575e-27
KB = 1.380649e-23
GM_MARS = 4.282837e13
REX_M = (3389.5+200)*1000
AREA = 4*pi*(REX_M*100)**2
FACTOR = AREA*MH*YEAR  # kg per Earth year per (atom cm^-2 s^-1)
GOAL = 3.02e8
START = '2021-02-07T10:59:32'
STOP = '2022-12-26T10:06:30'

def date(s):
    return datetime.fromisoformat(s)

def record():
    f = Path(__file__).with_name('emus-thermal-flux.csv')
    with f.open(newline='') as rows:
        t = [(date(r['utc']),float(r['thermal_h_atoms_cm2_s']),
              float(r['h_number_cm3']),float(r['h_temperature_k']))
             for r in csv.DictReader(rows)]
    assert len(t)==131 and all(b[0]>a[0] for a,b in zip(t,t[1:]))
    return t

def integral(rows, a, b, max_gap=float('inf')):
    duration, terms = [], []
    for (l, x, *_), (h, y, *__) in zip(rows,rows[1:]):
        delta=(h-l).total_seconds()/D
        u=max(l,a); v=min(h,b)
        if v<=u or delta>max_gap:
            continue
        du=(u-l).total_seconds()/D
        dv=(v-l).total_seconds()/D
        # Analytic integral of straight line segment, times in Earth days.
        z=x*(dv-du)+(y-x)*(dv**2-du**2)/(2*delta)
        terms.append(z)
        duration.append(dv-du)
    return fsum(duration), fsum(terms)

def main():
    r=record()
    assert sum(date(START)<=t<date(STOP) for t,*_ in r)==79
    rel=[]
    for t,f,n,T in r:
        lam = GM_MARS*MH/(REX_M*KB*T)
        v = sqrt(2*KB*T/MH)*(1+lam)*exp(-lam)/(2*sqrt(pi))
        rel.append(abs(n*100*v/f-1))
    assert max(rel)<0.0041
    peak=max(f for _,f,*_ in r)
    d,i=integral(r,r[0][0],r[-1][0])
    assert abs(FACTOR*i/d-51373087)<2
    g=[]
    for (t0,f0,*_), (t1,f1,*__) in zip(r,r[1:]):
        v=(t1-t0).total_seconds()/D
        g.append(v*(f1-f0)/log(f1/f0) if f1!=f0 else v*f0)
    assert abs(FACTOR*fsum(g)/d-51064941)<2
    print(f'Archive: {len(r)} retrievals; peak {peak:.7g} atoms cm^-2 s^-1; annualized peak {peak*FACTOR:.5g} kg')
    print(f'Full archive window: {d:.2f} days; linear time mean {FACTOR*i/d:.6g}; log-linear {FACTOR*fsum(g)/d:.6g} kg/Earth year')
    print(f'Jeans formula reproduces archived flux at 200 km to at worst {100*max(rel):.3f}%')
    n=(date(STOP)-date(START)).total_seconds()/D
    for cap in (10,14,60):
        obs,amount=integral(r,date(START),date(STOP),cap)
        covered=FACTOR*amount/obs
        peak_fill=FACTOR*(amount+(n-obs)*peak)/n
        req=(GOAL*n/FACTOR-amount)/(n-obs)
        print(f'MY36 bridges <= {cap} d: {obs:.2f}/{n:.2f} d; covered mean {covered:.6g}; peak-fill {peak_fill:.6g}; +39% {1.39*peak_fill:.6g} kg/Earth year; gap needed {req:.6g} atoms cm^-2 s^-1')
        if cap==14:
            assert abs(covered-79290322)<2 and abs(peak_fill-132203376)<2
            assert abs(req/peak-3.295835)<.0001
    print(f'Benchmark: {GOAL:.6g} kg/Earth year = {GOAL/FACTOR:.6g} H atoms cm^-2 s^-1')
if __name__=='__main__':
    main()

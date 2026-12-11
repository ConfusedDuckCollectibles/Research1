"""Replay published rounded parameters, not a fit to cosmological data."""
from math import sqrt,atanh
import mpmath as m
from mass import Model
from curvature import calc
from robustness import range_box

def extremum(fun,left,right):
    for _ in range(100):
        x=(left*2+right)/3
        y=(left+right*2)/3
        if fun(x)<fun(y):right=y
        else:left=x
    return (left+right)/2

def crossing(fun,left,right):
    sign=fun(left)>0; assert sign!=(fun(right)>0)
    for _ in range(75):
        mid=(left+right)/2
        if (fun(mid)>0)==sign:left=mid
        else:right=mid
    return (left+right)/2

rounded = {
    'late +FS': ('-.83','-.63','.295','.059','.049'),
    'late no FS': ('-.83','-.62','.299','.057','.049'),
}
boxes = {
    'late +FS': [('-.835','-.825',5),('-.635','-.625',5),('.2945','.2955',3),('.0585','.0595',3)],
    'late no FS': [('-.835','-.825',5),('-.625','-.615',5),('.2985','.2995',3),('.0565','.0575',3)],
}
for label, par in rounded.items():
    ahead=tuple(map(float,par))
    model=Model(*map(m.mpf,par),m.mpf('.25'),True)
    def f(z):return calc(z,*ahead)
    for z in [0.,.05,.15,.42,.6,.75,.8,.9,1.,1.2,1.5,2.0,2.6,3.3,3.5,4.0,6.,20.,100.]:
        a=f(z);b=model.summary(z)
        assert abs(a[0]-b[1])<2e-10
        assert abs(a[1]-b[0])<2e-12
    peak=extremum(lambda z:f(z)[0],.6,1.)
    high=extremum(lambda z:-f(z)[1],2.4,4.6)
    low_zero=crossing(lambda z:f(z)[0],.05,.4)
    high_zero=crossing(lambda z:f(z)[0],1.,1.5)
    print(label, f"curvature episode {low_zero:.4f}–{high_zero:.4f}")
    print(f"  min at z={peak:.4f}: m_eff^2/H^2={f(peak)[0]:.3f}, k_sign={f(peak)[2]:.6f} h/Mpc")
    print(f"  force at z=0.05: {f(.05)[1]:.8f}; peak z={high:.4f}, force={f(high)[1]:.6f}")
    assert f(peak)[2] < .003 and f(peak)[2] > .002
    for z in ('.75','3.5'):
        mu,F,K=range_box(boxes[label]+[('.047','.051',3),('0','.00011',1)],z)
        assert K[0]>0
        if z=='.75':
            assert mu[1]<-28
            print("  z=.75: every rounding subbox has positive kinetic energy and m_eff^2/H^2 < -28")
        else:
            assert F[0]>.138 and F[1]<.155
            print("  z=3.5: every rounding subbox has short-distance-limit force fraction between 0.138 and 0.155")
# Eq. (21), separate explicit scalar model; no redshift assigned to the peak.
for delta,sigma in [(0.047,0.057),(0.051,0.050)]:
    s=sqrt(1-delta)
    t=(1-s)/(1+s)
    beta=2*t/sigma
    test=delta/(2*sigma)*(1-t*t)/(1-delta*(1+t)/2)
    assert abs(beta-test)<1e-14
    print(f"Explicit step delta={delta}: maximum force coefficient {2*beta*beta:.6f}")

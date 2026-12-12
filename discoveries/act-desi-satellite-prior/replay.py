from pathlib import Path
import sys
import fitz
import numpy as np
from scipy.stats import norm
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq


def get_curves(file, midpoint=False):
    with fitz.open(file) as doc:
        ps=doc[7].get_drawings()
        # Fig. 3(a), v1, tick centers (0%,10%; A=1.0,0.9).
        x0,x10=97.154892,136.472015
        y1,y09=345.217,364.520
        def xcal(x):return 10*(x-x0)/(x10-x0)
        def ycal(y):return 1-.1*(y-y1)/(y09-y1)
        def blue(c):return c is not None and .11<c[0]<.14 and .45<c[1]<.49 and .69<c[2]<.74
        color=[d for d in ps if 93<d['rect'].x0<279 and 280<d['rect'].y0<424]
        band=next(d for d in color if d['type']=='f' and blue(d['fill']) and len(d['items'])>1000)
        curve=next(d for d in color if d['type']=='s' and blue(d['color']) and len(d['items'])==8)
        dots=sorted((d['rect'].x0+d['rect'].x1)/2 for d in color if d['type']=='fs' and blue(d['fill']) and len(d['items'])==8)
        assert len(dots)==9
        # Each x coordinate has two y values: use the two boundaries of the
        # full polygon. PDF rounding at shared points is negligible.
        bnd={}
        for t,a,b in band['items']:
            assert t=='l'
            for pt in [a,b]:
                bnd.setdefault(round(pt.x,4),set()).add(pt.y)
        bx=sorted(bnd)
        assert len(bx)==901 and all(len(bnd[b])==2 for b in bx)
        l=np.array([ycal(max(bnd[b])) for b in bx])
        u=np.array([ycal(min(bnd[b])) for b in bx])
        xy=[curve['items'][0][1]]+[q[2] for q in curve['items']]
        cx=np.array([xcal(pt.x) for pt in xy])
        ca=np.array([ycal(pt.y) for pt in xy])
        assert max(abs(np.array(dots)-np.array([q.x for q in xy])))<3.0
        xs=np.array([xcal(q) for q in bx])
        m=np.interp(xs,cx,ca)
        assert max(abs(m-(u+l)/2))<.0013
        return xs,(u+l)/2 if midpoint else m,(u-l)/2


def fit(x,mu,sig,a,b):
    assert x[0]-.001<=a<b<=x[-1]+.001
    P,q=leggauss(8)
    z=np.r_[a,x[(x>a)&(x<b)],b]
    left,right=z[:-1,None],z[1:,None]
    sample=(left+right)/2+(right-left)/2*P
    wt=(right-left)*q/(2*(b-a))
    mu_t=np.interp(sample,x,mu)
    sig_t=np.interp(sample,x,sig)
    m=np.sum(wt*mu_t)
    var=np.sum(wt*(sig_t**2+(mu_t-m)**2))
    p=np.sum(wt*norm.sf((1-mu_t)/sig_t))
    return m,sqrt_np(var),p,norm.isf(p)

def sqrt_np(x):return float(np.sqrt(x))


def main(pdf):
    x,m,s=get_curves(pdf)
    tail=norm.sf((1-m)/s)
    print('prior support in percent; A mean, SD, P(A>=1), Gaussian one-sided Z')
    for a,b in [(10,30),(10,20),(15,25),(16,20),(20,30),(5,30),(0,30),(0,40)]:
        print(a,b,*[f'{v:.8f}' for v in fit(x,m,s,a,b)])
    print('conditional satellite fraction (%) and theta')
    for a in [0,2,4,6,8,10,12,16,18,19,20,25,30,35,40]:
        mm,ss=np.interp(a,x,m),np.interp(a,x,s); print(a,mm,ss,norm.sf((1-mm)/ss))
    for a,b in [(10,30),(0,10),(15,25),(16,20),(5,10)]:
        z=np.r_[a,x[(x>a)&(x<b)],b]
        f=lambda q:norm.sf((1-np.interp(q,x,m))/np.interp(q,x,s))
        ps=np.array([f(q) for q in z])
        # No assumption that the satellite prior has a density.
        print('arbitrary',a,b,'tail',ps.min(),ps.max(),'Z min/max',norm.isf(ps.max()),norm.isf(ps.min()),'max f',z[ps.argmax()])
    p=fit(x,m,s,10,30)[2]
    for a in [0,2,4,6,8,10]:
        p2=norm.sf((1-np.interp(a,x,m))/np.interp(a,x,s))
        w=min(1,max(0,(norm.sf(2)-p)/(p2-p))) if p2>norm.sf(2) else float('nan')
        print('mix satellite f at',a,'required weight for Z<=2',w)
    baseline=fit(x,m,s,10,30)
    for edge in (11,12,13,15):
        share=(edge-10)/20*fit(x,m,s,10,edge)[2]/baseline[2]
        print(f"Tail contribution from 10–{edge}% satellites: {share:.8f}")
    for lo,hi in [(0,5),(5,10)]:
        alt=fit(x,m,s,lo,hi)
        weight=(norm.sf(2)-baseline[2])/(alt[2]-baseline[2])
        print(f"Uniform {lo}–{hi}% outside component: P_tail={alt[2]:.8f}, mixture weight for Z=2 is {weight:.8f}, A_mean_at_boundary={(1-weight)*baseline[0]+weight*alt[0]:.8f}")
    zcut=brentq(lambda f:(1-np.interp(f,x,m))/np.interp(f,x,s)-2,8,10)
    print(f"Fixed-f threshold for Z=2: {zcut:.5f}%")
    # Independently use polygon midpoint, then an ordinary dense trapezoidal grid.
    xx,mm,ss=get_curves(pdf,midpoint=True)
    gg=np.linspace(10,30,50001)
    qq=np.trapezoid(norm.sf((1-np.interp(gg,xx,mm))/np.interp(gg,xx,ss)),gg)/20
    assert abs(norm.isf(qq)-baseline[3])<.03
    print(f"Midpoint/trapezoid cross-check: P_tail={qq:.8f}, Z={norm.isf(qq):.6f}")
    print('10/30 coarse convergence')
    for n in [501,5001,50001]:
        zz=np.linspace(10,30,n);mm=np.interp(zz,x,m);ss=np.interp(zz,x,s)
        p_grid=np.trapezoid(norm.sf((1-mm)/ss),zz)/20
        print(n,p_grid,norm.isf(p_grid))
if __name__=='__main__':main(Path(sys.argv[1]))

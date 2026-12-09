"""Geometric projection of the Gaia DR4 galaxy-level anisotropy summaries."""
from math import cos,sin,tau,isclose,sqrt
from fractions import Fraction as F
# Ellipticity e, fixed-axis beta median, marginal high, radial beta median, marginal low
rows=[
 ("Fornax", ".31", ".54", ".65", ".39", ".27"),
 ("Sculptor", ".29", ".42", ".52", ".22", ".05"),
 ("Ursa Minor", ".52", ".66", ".78", ".33", ".03"),
]
for name, *raw in rows:
 e,A,Ahi,R,Rlo=map(F,raw)
 q=1-e
 g=(1-q)/(1+q)
 d=A/(2-A)
 def proj(d,g):return 2*d*g/(1+d*g)
 G=R/((2-R)*d)
 print(name,'q',float(q),'leakage beta',float(proj(d,g)), 'capped by upper axis box',float(proj(Ahi/(2-Ahi),g)),
       'observed radial',float(R),'required quadrupole',float(G), 'effective axis ratio',float((1-G)/(1+G)))
 # Direct quadrature projecting the full two-by-two tensor. Two complete
 # elliptical rings may have different intrinsic anisotropies and amplitudes.
 N=4096; vr=vt=0.
 for scale in [0.7,1.3]:
    for i in range(N):
        t=tau*(i+.5)/N
        x=cos(t);y=float(q)*sin(t)
        w=x*x+y*y
        vr+=scale*(x*x+float(1-A)*y*y)/w
        vt+=scale*(y*y+float(1-A)*x*x)/w
 assert isclose(1-vt/vr,float(proj(d,g)),abs_tol=1e-12)
 # Independent prediction from the paper's rounded major and minor dispersions.
 a,b={"Fornax":(14.7,10.0),"Sculptor":(11.,8.4),"Ursa Minor":(9.8,5.7)}[name]
 print('  dispersion-input beta',float(proj((a*a-b*b)/(a*a+b*b),g)))
 if name=="Fornax":assert proj(Ahi/(2-Ahi),g)<Rlo

# The smallest ratio max(w)/min(w) of angular information weights that can
# produce the observed contrast, in this fixed-covariance ellipse, is sharp.
# At hypothesized expectation h, maximize E[w*(Z-h)] by setting w to its
# maximum on Z>h and its minimum on Z<h, with Z=cos(2*physical azimuth).
from math import atan, tan
for name,*raw in rows:
    e,A,Ahi,R,Rlo=map(float,raw)
    q=1-e
    d=A/(2-A)
    h=R/((2-R)*d)
    # Work on one quarter ellipse, add symmetry afterwards. Threshold Z=h:
    theta0=atan(sqrt((1-h)/(1+h))/q)
    zp=atan(q*tan(theta0))
    # Antiderivative Z(theta) = [(1+q²)*theta - 2*q*atan(q*tan(theta))]/(1-q²)
    zint=((1+q*q)*theta0-2*q*zp)/(1-q*q)
    # Direct algebra: Z = (1+q²)/(1-q²) - [2q²/(1-q²)]/(cos²+q²sin²)
    # integral inverse denominator = atan(q*tan(theta))/q.
    positive=zint-h*theta0
    g=(1-q)/(1+q)
    Rmin=1+(h-g)*(tau/4)/positive
    p=m=0.
    N=65536
    for i in range(N):
        th=(i+.5)*tau/(4*N)
        z=(cos(th)**2-q*q*sin(th)**2)/(cos(th)**2+q*q*sin(th)**2)
        p+=max(z-h,0.);m+=max(h-z,0.)
    assert isclose(Rmin,m/p,rel_tol=1e-7),(Rmin,m/p)
    print(name,'minimum angular weight contrast',round(Rmin,5))

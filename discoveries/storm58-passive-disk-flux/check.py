"""Reproduce a conditional passive, flat-disk flux bound for STORM 58.

No raw telescope data are used. Python 3 standard library only.
"""
from math import acos, asin, degrees, exp, expm1, pi, sqrt

H, C, K = 6.62607015e-34, 299792458.0, 1.380649e-23
AU = 149597870700.0
PC = AU * 648000 / pi
RJ = 71492000.0

def planck(lam_micron, kelvin):
    v = C / (lam_micron * 1e-6)
    q = H * v / (K * kelvin)
    return 0.0 if q >= 700 else 2 * H * v**3 / C**2 / expm1(q)

def temperature(x, tp, exact):
    u = 1 / x
    g = (asin(u) - u * sqrt(max(0.0, 1-u*u))) / pi if exact else (2/(3*pi))*u**3
    return tp * g**0.25

def simpson(f, a, b, n=16384):
    assert n % 2 == 0
    dx = (b-a)/n
    return dx/3 * (f(a)+f(b)+sum((4 if j%2 else 2)*f(a+j*dx) for j in range(1,n)))

def bounds(lam, tp=2251, rp=2.30*RJ, d=390*PC, exact=True, outer=100.0):
    # Equal-area annuli in y=x². Since the temperature decreases with x,
    # left and right sums bracket the face-on flux inside the cutoff.
    f = lambda y: planck(lam, temperature(sqrt(y),tp,exact))
    grid = [1,1.7**2,2.4**2,4**2,8**2,16**2,32**2,64**2,outer**2]
    lower = upper = 0.0
    for a,b in zip(grid,grid[1:]):
        n=3000
        dy=(b-a)/n
        middle=sum(f(a+j*dy) for j in range(1,n))
        lower += (middle+f(b))*dy
        upper += (middle+f(a))*dy
    # Enclose the extension outside the cutoff. At x >= outer, the exact
    # heating integral is <= the far-field expression / sqrt(1-outer^-2).
    # Put z=x^(3/4), where d(x²)=(8/3)z^(5/3)dz <= (8/3)z² dz.
    v=C/(lam*1e-6)
    t0=tp*(2/(3*pi)/sqrt(1-outer**-2))**.25
    a=H*v/(K*t0); z=outer**.75
    tail=(2*H*v**3/C**2)*(8/3)*exp(-a*z)/(1-exp(-a*z))*(z*z/a+2*z/a**2+2/a**3)
    scale=pi*(rp/d)**2*1e32
    return scale*lower, scale*(upper+tail)

def conditional_color_bound(tbb, tp=2251, rp=2.30*RJ, d=390*PC, rgate=1.3881):
    # For any grey filling f(x) in [0,1], require F162 <= q*F250.
    # Then F250 <= ∫[B250 - L*(B162-q B250)]_+ d(projected area).
    # The positive part can include all material outside rgate: the
    # ratio B162/B250 decreases monotonically with radius.
    q=planck(1.62,tbb)/planck(2.5,tbb)
    tg=temperature(rgate,tp,True)
    lam=1/(planck(1.62,tg)/planck(2.5,tg)-q)
    assert lam > 0
    def contrast(x):
        t=temperature(x,tp,True)
        l=planck(2.5,t)
        return 2*x*max(0.0,l-lam*(planck(1.62,t)-q*l))
    # Nonmonotone contrast is integrated twice for numerical convergence.
    # The extension past 100 Rp is negligible (the separate flux bound at
    # 2.5 um bounds this contrast tail after multiplication by (1+lam*q)).
    grid=sorted(set([rgate, max(2,rgate),4,8,16,32,64,100]))
    scale=pi*(rp/d)**2*1e32
    results=[scale*sum(simpson(contrast,a,b,n) for a,b in zip(grid,grid[1:])) for n in [1024,2048]]
    assert abs(results[0]-results[1])<1e-5
    return results[-1]

def main():
    rp=2.30*RJ
    apparent=18.7; r=rp/(0.0080*AU)
    cos_b=0.81*r
    cos_max=1.34*r
    far=bounds(2.5,exact=False)
    finite=bounds(2.5)
    assert far[0]<37.3491<far[1]
    assert finite[0]<49.5598<finite[1]
    print("Face-on 2.5-micron flux brackets (uJy):",far,finite)
    print("Inclination cosines, center and most favorable aligned grazing:",cos_b,cos_max)
    print("Exact finite source, aligned caps (uJy):",finite[1]*cos_b,finite[1]*cos_max)
    assert finite[1]*cos_max<9.14
    print("Minimum inclination difference at nominal values (deg):",
          degrees(acos(cos_max)-acos(apparent/finite[1])))
    c=conditional_color_bound(1027.0)
    print("Equal-or-redder 1027 K monochromatic color: face-on",c,"grazing",c*cos_max)
    assert abs(c-21.0337)<0.01 and c*cos_max<3.89
    print("Isothermal 1027 K projected area / host projected area:",
          apparent/(planck(2.5,1027)*pi*(rp/(390*PC))**2*1e32))
    # Intentionally favorable marginal corner, not a sampled posterior:
    # higher host radius/temp and moon radius, smaller semimajor axis,
    # red-color allowance corresponding to the upper temperature.
    rpx=2.46*RJ
    x=conditional_color_bound(1137.0,tp=2353,rp=rpx,rgate=1.25784)
    print("Favorable marginal corner with matched color (uJy):",
          x*1.68*rpx/(0.0058*AU))
if __name__=="__main__":
    main()

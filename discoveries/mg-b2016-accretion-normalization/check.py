"""MG B2016+112 arithmetic and band-normalization check; Python standard library."""
import math
from dataclasses import dataclass

# Huyan et al. Table 2, Sections 4.2.1–2 and Conclusion (5).
@dataclass(frozen=True)
class Img:
    name:str
    sigma:float
    L1350:float
    mu:float
    published_lower:float
    reported_uv:float
    LX_huyan:float
    reported_x:float

rows=[Img("A",605,4.3e44,2,5.5e6,.47,4.3e43,.9),
      Img("B",611,5.3e44,2,6.3e6,.51,4.3e43,1.6),
      Img("C",599,3.5e44,350,4.8e6,.04,1.0e43,.5)]
masspow=.53
ke=1.26e38
def mass(sig,L):
    return 10**6.66*(2.35*sig/1000)**2*(L/1e44)**masspow
def rr(L,M,k):
    return k*L/(ke*M)
for d in rows:
    apparent=mass(d.sigma,d.L1350)
    one_lower=apparent*10**(-.56)
    lens_corrected=mass(d.sigma,d.L1350/d.mu)
    assert abs(one_lower/d.published_lower-1)<.012
    assert math.isclose(lens_corrected,apparent/d.mu**masspow,rel_tol=1e-12)
    Luv=d.L1350/d.mu
    ultraviolet=[rr(Luv,M,3.81) for M in [d.published_lower,apparent,lens_corrected]]
    xray=[rr(d.LX_huyan,M,30) for M in [d.published_lower,apparent,lens_corrected]]
    assert abs(ultraviolet[2]-d.reported_uv)<.005
    print(d.name,'apparent, minus 0.56 dex, lens-adjusted central M, millions of solar masses:',
          [round(q/1e6,4) for q in (apparent,one_lower,lens_corrected)])
    print('  UV Eddington fraction with table / apparent central / corrected central mass:',
          [round(q,4) for q in ultraviolet])
    print('  X Eddington fraction with Huyan X-ray luminosity and table / apparent central / corrected central mass:',
          [round(q,4) for q in xray])

def int_energy(a,b,gamma):
    p=2-gamma
    if p==0:return math.log(b/a)
    # Positive integral of E**(1-Gamma).
    return a**p*math.expm1(p*math.log(b/a))/p
def numeric_integral(a,b,gamma,n=8000):
    step=(b-a)/n
    y=[(a+i*step)**(1-gamma) for i in range(n+1)]
    return step/3*(y[0]+y[-1]+4*sum(y[1:-1:2])+2*sum(y[2:-1:2]))

# Schwartz et al. Figure 2/Section 3 and Table 2, source 2 (A+B).
# This is a LOWER bound: removing any absorption increases the broad band.
Lwide_lower=8.3e44
LX_quote=4.3e43
for g in (1.0,1.07,1.28,1.46,1.64,1.70,2.0):
    q=int_energy(2,10,g)/int_energy(2,30,g)
    qn=numeric_integral(2,10,g)/numeric_integral(2,30,g)
    assert math.isclose(q,qn,rel_tol=1e-10)
    low=Lwide_lower*q
    print('Gamma',g,'band fraction',round(q,6),'minimum unabsorbed 2-10',f'{low:.4e}',
          'times quoted',round(low/LX_quote,3))
    assert low>5.5*LX_quote

A,B,C=rows
mb=mass(B.sigma,B.L1350/B.mu);mc=mass(C.sigma,C.L1350/C.mu)
uv_rank=rr(C.L1350/C.mu,mc,3.81)/rr(B.L1350/B.mu,mb,3.81)
x_rank=rr(C.LX_huyan,mc,30)/rr(B.LX_huyan,mb,30)
threshold=B.mu*(mass(C.sigma,C.L1350)/mass(B.sigma,B.L1350)/(C.LX_huyan/B.LX_huyan))**(1/masspow)
print('C/B UV ratio with corrected mass:',uv_rank)
print('C/B X ratio with corrected mass but HOLDING Huyan quoted X luminosities:',x_rank)
print('C magnification at crossover under fixed X luminosities and fixed B magnification:',threshold)
assert uv_rank<.1 and x_rank>4.6

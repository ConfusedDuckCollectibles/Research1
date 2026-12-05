from math import sqrt, pi, log, log10
from cmath import sqrt as csqrt, exp
c=299_792_458
def ratio(ei,eb):
    i,b=sqrt(ei),sqrt(eb)
    Rs=((1-i)/(1+i))**2
    Rb=((i-b)/(i+b))**2
    return (1-Rs)**2*Rb/Rs
def approx(ei,eb,f,t,db):
    return log(ratio(ei,eb)/10**(db/10))/(2*pi*f*t)
for f,db in [(20e6,-29.2),(17.5e6,-26.8)]:
    for eb in (4.,4.5,21.,33.,40.):
        ei,t=3.15,17.55e-6
        x=approx(ei,eb,f,t,db)
        assert approx(ei,eb,f,t/2,db)==2*x
        d=c*t/(2*sqrt(ei))
        n=csqrt(ei*(1-1j*x))
        echo=ratio(ei,eb)*abs(exp(-2j*(2*pi*f/c)*n*d))**2
        assert abs(10*log10(echo)-db)<.0002
        print(f'{f/1e6:4.1f} MHz, eps={eb:4.1f}: two-way {x:.7f}; half-delay {2*x:.7f}; exact forward power {10*log10(echo):.6f} dB')

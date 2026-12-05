from fractions import Fraction as F
from math import asinh, cosh, log10, sqrt

# Widen the paper's rounded best-fit values. Only the first potential drop
# needs analysis, so V >= 1.2 > 0 until that attempted first crossing.
assert F(4,9)/F(31,100) < F(6,5)**2  # T bound
assert 3000 < 55**2
assert 11**66 < 10**29 * 4**66       # e^66 < (11/4)^66 < 10^29
assert F(3000,2)*F(1,10**17)**2 == F(15,10**32)
assert F(15,10**32) < 1
om,M,V0,v=0.320,2950.,2.27,10**(-1.41)
Vminimum=V0-M*v*v/4
required=sqrt(2*(V0-1.21)/M)
for label,T in [('matter-only',2/(3*sqrt(om))),('matter+positive-minimum',2*asinh(sqrt(Vminimum/(3*om)))/(3*sqrt(Vminimum/3)))]:
 x=10**(-46.1)*cosh(sqrt(M)*T)
 print(label,'H0 t0 ceiling',T,'growth ceiling',cosh(sqrt(M)*T),'field ceiling',x,'drop ceiling',.5*M*x*x,'seed lower bound',required/cosh(sqrt(M)*T),'gap decades',log10(required/x))
print('first target necessary field',required)

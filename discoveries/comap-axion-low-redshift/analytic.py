from fractions import Fraction as F
from math import expm1, isclose, tanh, sqrt
from itertools import product

mass = F(662607015, 1602176634) / 50
assert F('34')*(1+F('1.6')) == F('88.4')
assert F('34')*(1+F('.5')) == 51
assert F('96.8')/34-1>F('1.6')
assert F('108.8')/34-1==F('2.2')
print('mass reach:', float(mass*51), float(mass*F('88.4')))
c=6.62607015e-25/(1.380649e-23*2.7255)
# Method 1: emitted photon energy and arrival time, times linewidth conversion.
# Master response per comoving column and unit g^2.
def F1(z,f):
  f_rest=f*(1+z)
  return f_rest**3 / (1+z)**2 * (1+2/expm1(c*f_rest/(1+z)))
# Method 2: use d_L = (1+z)d_M, M = Sigma_com * d_M^2 * Omega.
def F2(z,f):
  M = 8.1e10 * 4.8e-6 * 2222**2
  dL=(1+z)*2222
  stim=1/tanh(c*f/2)
  g2_to_power=(f*(1+z))**3
  return g2_to_power * M/dL**2 * stim / (8.1e10*4.8e-6)
for f,a,b in product(range(26,35),[0,.3,.5,1.,1.6],[2.4,2.6,2.81,3.4]):
  g=sqrt((1+a)/(1+b))
  assert isclose(sqrt(F1(a,f)/F1(b,f)),g,rel_tol=1e-15)
  assert isclose(sqrt(F2(a,f)/F2(b,f)),g,rel_tol=1e-15)
print('4x gain needs (independent equal-noise count multiplier):',
      (4/sqrt(1.3/3.6))**4)

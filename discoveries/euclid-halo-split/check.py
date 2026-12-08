"""Consistency checks for arXiv:2612.06413v1."""
from math import cos, sin, pi, sqrt, erfc, hypot, isclose

for name, delta, sigma in [('early',.015,.035),('late',.430,.102)]:
    z=abs(delta/sigma)
    print(name, 'split |d|/s, Gaussian 95% interval, nominal p:',
          f'{z:.8f}', [round(delta-1.959964*sigma,6), round(delta+1.959964*sigma,6)],
          f'{erfc(z/sqrt(2)):.8g}')
assert abs(.015/.035)<1 and abs(.430/.102)>4
print('Morphology contrast, independent and most favorable correlation:',
      f'{.045/hypot(.015,.051):.8f}', f'{.045/abs(.051-.015):.8f}')

for n in (64,2048,65536):
    a=[2*pi*j/n for j in range(n)]
    def coef(field, basis): return sum(field(x)*basis(x) for x in a)/sum(basis(x)**2 for x in a)
    s=lambda x:sin(2*x)
    c=lambda x:cos(2*x)
    printed=lambda x:cos(2*x+pi/4)
    true=(coef(s,c),coef(s,s))
    bad=(coef(printed,c),coef(printed,s))
    assert isclose(true[0],0,abs_tol=1e-13) and isclose(true[1],1,abs_tol=1e-13)
    assert isclose(bad[0],1/sqrt(2),abs_tol=1e-13) and isclose(bad[1],-1/sqrt(2),abs_tol=1e-13)
    print(n, 'reference and printed (cos,sin) coefficients', tuple(map(lambda x:round(x,10),true)), tuple(map(lambda x:round(x,10),bad)))

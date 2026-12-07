#!/usr/bin/env python3
"""Independent residue scan for the sub-million fields, and CM model checks."""
from hashlib import sha256
from math import isqrt
from pathlib import Path
from fractions import Fraction
import argparse
from flint import acb,arb,ctx
from sympy import isprime
from spectrum import read
ctx.prec=320
D=163
w=(1+acb(0,1)*arb(D).sqrt())/2
A,B=-2174420,1234136692
c4=-48*A
c6=-216*(1+4*B)
delta=Fraction(c4**3-c6**2,1728)
j=-262537412640768000
assert delta==-(D**3) and c4**3==j*delta and c4==104372160
assert w.modular_j().imag.contains(0) and w.modular_j().real.unique_fmpz()==j
forms={(a,b,(b*b+D)//(4*a)) for a in range(1,isqrt(D//3)+1) for b in range(-a,a+1)
       if (b*b+D)%(4*a)==0 and a<=(b*b+D)//(4*a)
       and not((abs(b)==a or a==(b*b+D)//(4*a)) and b<0)}
assert forms=={(1,1,41)}
ap=argparse.ArgumentParser()
ap.add_argument('--file',default='part2.out')
ap.add_argument('--bounds',default='bounds.csv')
a=ap.parse_args()
v=read(a.file)
raw=''.join(f'{i} {r} {s}\n' for i,(r,s) in v.items()).encode()
print('All exact coefficients SHA256:',sha256(raw).hexdigest())
v=[(r,s) for r,s in v.values() if r or s]
shape={int(p):(int(m),int(u)) for p,m,u in (l.split(',') for l in Path(a.bounds).read_text().splitlines()[1:])}
assert set(p for p,(m,u) in shape.items() if p<=10**6)=={p for m in range(1,2001,2)
    if (p:=(m*m+163)//4)<=10**6 and isqrt(4*p)==m and isprime(p)}
for p,(m,u) in shape.items():
    if p>10**6:break
    ra,rb=(p+1+m)*pow(2,-1,p)%p,(p+1-m)*pow(2,-1,p)%p
    assert all((x*x-x+41)%p==0 for x in (ra,rb))
    appears=any((x+y*ra)%p==0 or (x+y*rb)%p==0 for x,y in v)
    assert u==p+4*m+(1 if appears else -1)
print('All 541 sub-million bounds independently tested by direct residues.')

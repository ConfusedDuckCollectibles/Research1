"""Compare exact ball outputs and filter the primitive Igusa residues."""
from math import isqrt
from pathlib import Path
from sympy import factorint
import json
def read(p):
    rows={int(a):(int(b),int(c)) for a,b,c,*_ in
            (x.split() for x in Path(p).read_text().splitlines())}
    assert set(rows)==set(range(1,13));return rows
def prime(p):return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
r=read('exact1.out')
assert r==read('exact2.out')
# Raw sign is the negative of KNRR's J; this does not affect zero checks.
scale=2**6*3**2*5*7
zeros=[i for i,(a,b) in r.items() if a==b==0]
assert zeros==[7,10,11,12]
out={}; primes=set()
for i,(a,b) in r.items():
    assert a%scale==b%scale==0
    a//=scale;b//=scale
    if not (a or b):continue
    norm=a*a+a*b+5*b*b
    factors={int(p):int(e) for p,e in factorint(norm).items()}
    z=1
    hits=[]
    for p,e in factors.items():
        assert prime(p); z*=p**e
        if p in (2,19):continue
        roots=[u for u in range(p) if (u*u-u+5)%p==0]
        assert len(roots) in (0,2)
        for u in roots:
            if (a+b*u)%p==0:hits.append([p,u]);primes.add(p)
    assert z==norm
    out[str(i)]=dict(a=a,b=b,norm=norm,factors=factors,split_residues=hits)
assert primes=={5,7,17,43,73}
eligible=[]
for p in sorted(primes):
    # For coefficient-one generators, solve a^2+a+5=p by exact enumeration.
    ans=[z for z in range(0,isqrt(p)+1) if z*z+z+5==p]
    for z in ans:
        a,b=1,0
        for e in range(1,31):
            a,b=a*z-5*b,a+(z+1)*b
            assert a*a+a*b+5*b*b==p**e
            if abs(b)==1 and abs(2*a+b)==isqrt(4*p**e):
                eligible.append([p,e,abs(2*a+b)])
assert eligible==[[5,7,559]]
record=dict(primitive_igusa_scale=scale,decomposable_labels=zeros,
            classes=out,ordinary_split_exception_primes=sorted(primes),
            eligible_exceptions=eligible)
Path('spectrum19.json').write_text(json.dumps(record,indent=2)+'\n')
print('Arithmetic residues',sorted(primes),'eligible exception',eligible)

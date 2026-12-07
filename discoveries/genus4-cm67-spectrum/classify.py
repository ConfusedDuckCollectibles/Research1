"""Exact CM reduction tests after the two normalized theta calculations."""
from collections import defaultdict
from fractions import Fraction
from functools import reduce
from math import gcd, isqrt, prod, comb
from itertools import product
from pathlib import Path
import re
import argparse
from sympy import Poly, factorint, isprime, sqrt_mod, legendre_symbol, symbols
from period import hmat
N=301
def table(fn):
    rows=[tuple(map(int,s.split()[:3])) for s in Path(fn).read_text().splitlines()]
    data={i:(a,b) for i,a,b in rows}
    assert list(data)==list(range(1,N+1))
    return data

def catalogue_mass(file,num,expected):
    s=Path(file).read_text().split('&Gram')[0]
    assert int(re.search(r'contains (\d+) classes',s)[1])==num
    orders=[prod(int(p)**int(v or '1') for p,v in
                 re.findall(r'(\d+)(?:\^(\d+))?',line))
            for line in re.findall(r'\|Aut\| = ([^\n]+)',s)]
    assert len(orders)==num and sum(Fraction(1,o) for o in orders)==expected
    print('Catalogue',file,num,'mass',expected,flush=True)

def primes_finitely(p):
    if p<2**64:
        return isprime(p)
    if not isprime(p):
        return False
    # Full n−1 Pocklington certificate with recursively certified factors.
    fs=factorint(p-1)
    if prod(q**e for q,e in fs.items())!=p-1 or not all(primes_finitely(q) for q in fs):
        return False
    for q in fs:
        if not any(pow(a,p-1,p)==1 and gcd(pow(a,(p-1)//q,p)-1,p)==1 for a in range(2,1000)):
            return False
    return True

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--factor',action='store_true');args=parser.parse_args()
    a=table('all1.txt')
    assert a==table('all3.txt')
    catalogue_mass('dim2.txt',4,Fraction(11,8))
    catalogue_mass('dim3.txt',17,Fraction(251,48))
    catalogue_mass('catalogue.txt',301,Fraction(112699,1152))
    # All principal product types: elliptic x (any 3-fold) or an unordered
    # pair of indecomposable surfaces. Uniqueness of ppav decomposition.
    deduced=17+comb(3+1,2)
    Z=[i for i,(a,b) in a.items() if a==b==0]
    print('Schottky zero labels',Z,'; count',len(Z),'; known decomposables',deduced,flush=True)
    assert len(Z)>=deduced
    if len(Z)!=deduced:
        print('At least',len(Z)-deduced,'indecomposable characteristic-zero Jacobian classes')
        return
    div=reduce(gcd,(v for rec in a.values() for v in rec))
    fs=factorint(div)
    assert prod(q**e for q,e in fs.items())==div and all(primes_finitely(q) for q in fs)
    assert set(fs)<={2,3,5,7,67}
    print('common content:',div,fs,flush=True)
    a={i:(u//div,v//div) for i,(u,v) in a.items() if i not in Z}
    bounds=[]
    for m in range(1,2001,2):
        p=(m*m+67)//4
        if p>10**6 or isqrt(4*p)!=m or not isprime(p):continue
        assert (m*m+67)==4*p and p>67
        roots=((1+m)*pow(2,-1,p)%p,(1-m)*pow(2,-1,p)%p)
        assert roots[0]!=roots[1] and all((r*r-r+17)%p==0 for r in roots)
        exceptions=[(i,r) for i,(a,b) in a.items() for r in sorted(roots) if (a+b*r)%p==0]
        if exceptions: print('exception_candidate_maximal_type',p,exceptions,flush=True)
        bounds.append((p,m,p+4*m+1 if exceptions else p+4*m-1))
    print('Candidate primes',len(bounds),'sharpened:',sum(v==p+4*m-1 for p,m,v in bounds),flush=True)
    with Path('bounds.csv').open('w') as f:
        f.write('field,trace_m,upper_bound\n' + ''.join(f'{p},{m},{b}\n' for p,m,b in bounds))
    if not args.factor:return
    geom=defaultdict(list);Nfac={}
    for i,(a,b) in a.items():
        n=a*a+a*b+17*b*b
        if n not in Nfac:
            factors=factorint(n)
            assert prod(p**k for p,k in factors.items())==n and all(primes_finitely(p) for p in factors),(i,n,factors)
            Nfac[n]=factors
        for p in Nfac[n]:
            if p<=7 or p==67 or legendre_symbol(-67,p)!=1:continue
            roots=sorted({int((1+u)*pow(2,-1,int(p))%p) for u in sqrt_mod(-67,p,all_roots=True)})
            for r in roots:
                if (a+b*r)%p==0:geom[int(p)].append((i,r))
        if i%20==0:print('factored through',i,flush=True)
    print('Exact good ordinary split exceptional rational primes:',len(geom),flush=True)
    with Path('spectrum.txt').open('w') as f:
        for p,l in sorted(geom.items()):
            f.write(f'{p} '+ ' '.join(f'{i}@{r}' for i,r in l)+'\n')

if __name__=='__main__':main()

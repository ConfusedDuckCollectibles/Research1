#!/usr/bin/env python3
"""Classify zeros and test both split residue places for each prime."""
import argparse,re
from collections import defaultdict
from fractions import Fraction
from functools import reduce
from itertools import product
from math import comb,gcd,isqrt,prod
from pathlib import Path
from sympy import factorint,isprime,sqrt_mod,legendre_symbol,Poly,symbols
D=163; D2=(D+1)//4
N=11438
def read(fn):
    rows=[list(map(int,line.split()[:3])) for line in Path(fn).read_text().splitlines()]
    assert [r[0] for r in rows]==list(range(1,N+1)),(fn,len(rows))
    return {i:(a,b) for i,a,b in rows}

def mass(fn,expected,num):
    s=Path(fn).read_text().split('&Gram',1)[0]
    assert int(re.search(r'contains (\d+) classes',s)[1])==num
    orders=[prod(int(p)**int(v or '1') for p,v in
                 re.findall(r'(\d+)(?:\^(\d+))?',line))
            for line in re.findall(r'\|Aut\| = ([^\n]+)',s)]
    assert len(orders)==num and sum(Fraction(1,n) for n in orders)==expected
    print(fn,num,expected,flush=True)

def certified_prime(p):
    if p<2**64:return bool(isprime(p))
    if not isprime(p):return False
    f=factorint(p-1)
    if prod(q**e for q,e in f.items())!=p-1:return False
    for q in f:
        if not certified_prime(q):return False
        if not any(pow(a,p-1,p)==1 and gcd(pow(a,(p-1)//q,p)-1,p)==1 for a in range(2,1000)):return False
    return True

def product_tree(values):
    """Balanced product and its intermediate levels."""
    t=[list(values)]
    if not t[0]:return [[1]]
    while len(t[-1])>1:
        r=t[-1]
        t.append([r[j]*r[j+1] if j+1<len(r) else r[j] for j in range(0,len(r),2)])
    return t

def batched_remainders(big,values):
    t=product_tree(values)
    r=[big % t[-1][0]]
    for lev in t[-2::-1]:
        r=[r[j//2] % modulus for j,modulus in enumerate(lev)]
    return r

def defect_one():
    x=symbols('x')
    for d in (2,3,4):
        t=d+1
        c=[range(1,int(Fraction(t,d)**k*comb(d,k))+1) for k in range(2,d+1)]
        found=[]
        for es in product(*c):
            f=Poly.from_list([1,-t]+[(-1)**k*v for k,v in enumerate(es,2)],x)
            if f.is_irreducible and f.count_roots(0,t)==d:found.append(f.as_expr())
        assert found==([x*x-3*x+1] if d==2 else [])
    assert all(abs(f.subs(x,1))==1 for f in (x-2,x*x-3*x+1))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--mode2',default='part2.out')
    ap.add_argument('--mode3',default='part3.out')
    ap.add_argument('--single-preview',action='store_true')
    ap.add_argument('--factor-all',action='store_true')
    ap.add_argument('--limit',type=int,default=10**6)
    ap.add_argument('--prefix',default='')
    cfg=ap.parse_args()
    v=read(cfg.mode2)
    if not cfg.single_preview:assert v==read(cfg.mode3)
    mass('dim2.txt',Fraction(27,8),8)
    mass('dim3.txt',Fraction(2315,48),111)
    mass('catalogue.txt',Fraction(6150955,1152),11438)
    zero=[i for i,q in v.items() if q==(0,0)]
    print('Complex zero count:',len(zero),'expected decompositions',111+comb(8,2),flush=True)
    assert len(zero)>=139
    Path('complex-zero.txt').write_text('\n'.join(map(str,zero))+'\n')
    if len(zero)>139:
        print('Non-decomposable complex zeros are present; classify them separately.')
        return
    v={i:ab for i,ab in v.items() if i not in set(zero)}
    d=reduce(gcd,(v for ab in v.values() for v in ab))
    v={i:(a//d,b//d) for i,(a,b) in v.items()}
    f=factorint(d)
    assert prod(q**e for q,e in f.items())==d and all(certified_prime(q) for q in f)
    print('common content',d,f,flush=True)
    defect_one()
    rows=[];split_hits=[]
    candidates=[(p,m) for m in range(1,isqrt(4*cfg.limit)+1,2)
                if (p:=(m*m+D)//4)<=cfg.limit and isqrt(4*p)==m and isprime(p)]
    prime_set={p for p,m in candidates}
    assert all(4*p-m*m==D and p>D for p,m in candidates)
    all_moduli=product_tree(sorted(prime_set))[-1][0]
    common_factors=prime_set.intersection(f)
    assert not common_factors,common_factors
    # Find exactly those tested primes that divide each norm, without factoring
    # the remaining integer. GCD of a squarefree prime product with the norm
    # includes every eligible prime and excludes all outside our cohort.
    hit=defaultdict(list)
    norms={i:a*a+a*b+D2*b*b for i,(a,b) in v.items()}
    distinct=sorted(set(norms.values()))
    cache={}
    for n,r in zip(distinct,batched_remainders(all_moduli,distinct)):
        g=gcd(n,r)
        div=factorint(g)
        assert prod(div)==g and all(p in prime_set for p in div)
        cache[n]=list(div)
    for i,n in norms.items():
        for p in cache[n]:hit[p].append(i)
    for p,m in candidates:
        roots=sorted({(1+m)*pow(2,-1,p)%p,(1-m)*pow(2,-1,p)%p})
        assert len(roots)==2 and all((r*r-r+D2)%p==0 for r in roots)
        hits=[(i,r) for i in hit[p] for r in roots if (v[i][0]+v[i][1]*r)%p==0]
        assert bool(hits)==bool(hit[p])
        rows.append((p,m,p+4*m+1 if hits else p+4*m-1))
        if hits:
            split_hits.append((p,hits));print('max-type exception',p,hits,flush=True)
    print('candidate fields',len(rows),'sharpened',len(rows)-len(split_hits),
          'limit',cfg.limit,flush=True)
    Path(cfg.prefix+'bounds.csv').write_text('field,trace_m,upper_bound\n'+''.join(f'{p},{m},{u}\n' for p,m,u in rows))
    Path(cfg.prefix+'max-type-exceptions.txt').write_text(''.join(f'{p} '+' '.join(f'{i}@{r}' for i,r in hits)+'\n' for p,hits in split_hits))
    if not cfg.factor_all:return
    assert all(q<=7 or q==D or legendre_symbol(-D,q)!=1 for q in f), "Common-content split primes need separate treatment."
    all_factors={};geom=defaultdict(list)
    for i,(a,b) in v.items():
        norm=a*a+a*b+D2*b*b
        if norm not in all_factors:
            fac=factorint(norm)
            assert prod(p**e for p,e in fac.items())==norm and all(certified_prime(p) for p in fac),(i,norm,fac)
            all_factors[norm]=fac
        for p in all_factors[norm]:
            if p<=7 or p==D or legendre_symbol(-D,p)!=1:continue
            for r in sorted({int((1+u)*pow(2,-1,int(p))%p) for u in sqrt_mod(-D,p,all_roots=True)}):
                if (a+b*r)%p==0:geom[int(p)].append((i,r))
        if i%100==0:print('factored through',i,flush=True)
    Path('spectrum.txt').write_text(''.join(f'{p} '+' '.join(f'{i}@{r}' for i,r in l)+'\n' for p,l in sorted(geom.items())))
    print('All eligible split exceptional primes:',len(geom),flush=True)

if __name__=='__main__':main()

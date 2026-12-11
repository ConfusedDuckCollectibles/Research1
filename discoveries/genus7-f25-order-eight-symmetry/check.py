#!/usr/bin/env python3
"""Replay finite arithmetic used in the order-eight obstruction."""
from itertools import product

def add(*a):
    out = set()
    for p in a:
        out ^= p
    return out

def mul(a,b):
    return add(*({i+j} for i in a for j in b))

def power(a,n):
    r = {0}
    for _ in range(n):
        r=mul(r,a)
    return r

def shift(a,k):
    return {i+k for i in a}

x = {-1,1}  # t^-1 + 25t + 10 mod 2
a = shift(mul(x,power(add(x,{0}),6)),7)
b = shift(mul(power(x,4),add(power(x,3),x,{0})),7)
assert a == mul({0,2},power({0,1,2},6))
assert b == mul({0,8},{0,3,6})
assert all((8-8//e)>1 for e in (2,4,8))
assert all((4-4//e)>1 for e in (2,4))

def v2(d):
    return (d & -d).bit_length()-1

def branches(budget, allowed, min_idx=0):
    if not budget:
        yield ()
    for i in range(min_idx,len(allowed)):
        d,e,c=allowed[i]
        if c<=budget:
            for tail in branches(budget-c,allowed,i):
                yield ((d,e),)+tail

def cube_mult(d,e):
    return 0 if d%3 else (8-8//e)*2**v2(d)

for h in (0,1):
    budget=12-8*(2*h-2)
    allowed=sorted((d,e,d*(8-8//e)) for e in (2,4,8)
                   for d in range(1,1+budget//(8-8//e)))
    slots={s for s in branches(budget,allowed)
           if sum(cube_mult(d,e) for d,e in s)==6}
    assert slots==({((1,2),(1,4),(3,4))} if h==0 else set())
print('Both Weil reductions and both order-eight branch budgets verified.')

def table(name):
    if name=='C8':
        return [[(i+j)%8 for j in range(8)] for i in range(8)]
    if name=='C2^3':
        return [[i^j for j in range(8)] for i in range(8)]
    # labels i+4j with i modulo 4 and j modulo 2
    sign = 1 if name=='C4xC2' else -1
    carry = 2 if name=='Q8' else 0
    def m(v,w):
        i,j=v%4,v//4
        k,l=w%4,w//4
        return (i+sign**j*k+carry*j*l)%4+4*((j+l)%2)
    return [[m(i,j) for j in range(8)] for i in range(8)]

for name in ('C8','C2^3','C4xC2','D8','Q8'):
    m=table(name)
    assert all(m[m[i][j]][k]==m[i][m[j][k]]
               for i,j,k in product(range(8),repeat=3))
    def order(i):
        j=i
        for n in range(1,9):
            if j==0:
                return n
            j=m[j][i]
        raise AssertionError('invalid group')
    chars=[]
    for val in product(range(2),repeat=7):
        u=(0,)+val
        if any(u) and all(u[m[i][j]]==u[i]^u[j] for i,j in product(range(8),repeat=2)):
            chars.append(u)
    counts=(sum(order(i)==2 for i in range(8)),sum(order(i)==4 for i in range(8)))
    assert counts=={'C8':(1,2),'C2^3':(7,0),'C4xC2':(3,4),'D8':(5,2),'Q8':(1,6)}[name]
    survivors=[]
    for p,q,r in product(range(1,8),repeat=3):
        if (order(p),order(q),order(r))!=(4,4,2):
            continue
        if any(u[p]^u[q]^u[r] for u in chars):
            continue
        if any(not (u[p] or u[q] or u[r]) for u in chars):
            continue
        survivors.append((p,q,r))
        genzero=[u for u in chars if (u[p],u[q],u[r])==(0,1,1)]
        assert len(genzero)==1
        kernel=[i for i in range(8) if not genzero[0][i]]
        assert len(kernel)==4 and order(p)==4 and p in kernel
    assert len(survivors)==(16 if name=='C4xC2' else 0),(name,survivors)
    print(name,'parity and spanning-compatible labelled tuples:',len(survivors))

for d in (2,3):
    def fldmul(i,j):
        return (i%5*(j%5)+d*(i//5)*(j//5))%5+5*((i%5*(j//5)+(i//5)*(j%5))%5)
    def sub(i,j):
        return (i%5-j%5)%5+5*((i//5-j//5)%5)
    def fldpow(i,n):
        out=1
        for _ in range(n): out=fldmul(out,i)
        return out
    radicands=[fldmul(fldmul(i,sub(i,1)),fldpow(sub(i,2),3)) for i in range(25)]
    assert radicands.count(0)==3
    from_roots=sum(sum(fldpow(y,8)==r for y in range(25)) for r in radicands)+1
    from_test=8*sum(r!=0 and fldpow(r,3)==1 for r in radicands)+4
    assert from_test==from_roots==84
    print('field non-square',d,'witness:',from_test)

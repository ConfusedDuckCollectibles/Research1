"""Exact arithmetic for aggregate missing treatment guesses."""
from fractions import Fraction as F
from itertools import product
from math import comb, prod

RANDOMIZED = (21, 23)  # active, sham; Figure 1
# active guess, sham guess, uncertain; Blinding Integrity.
TABLES = {"participants": ((6, 2, 9), (8, 3, 8)),
          "caregivers": ((7, 3, 7), (5, 10, 4))}

def allocations(n, k=3):
    if k == 1:
        yield (n,)
    else:
        for i in range(n+1):
            for tail in allocations(n-i,k-1):
                yield (i,)+tail

def exact(a,b):
    """Conditional Fisher-Freeman-Halton, probability-ordered two-sided."""
    na,nb = sum(a),sum(b)
    cols = tuple(x+y for x,y in zip(a,b))
    weight = lambda c: prod(comb(j,i) for i,j in zip(c,cols))
    w0 = weight(a)
    weights = [weight(c) for c in allocations(na,len(cols))
               if all(i<=j for i,j in zip(c,cols))]
    den = comb(na+nb,na)
    assert sum(weights)==den
    return F(sum(w for w in weights if w<=w0),den)

def diff(a,b,col=1):
    return F(b[col],sum(b))-F(a[col],sum(a))

def tv(a,b):
    ds = [diff(a,b,i) for i in range(3)]
    return sum(abs(x) for x in ds)/2

def binary(table,col=1):
    return tuple((r[col],sum(r)-r[col]) for r in table)

def fmt(x):
    return f"{float(x):.8f}"

def limits(seq):
    return f"{fmt(min(seq))} to {fmt(max(seq))}"

for name, table in TABLES.items():
    a,b=table
    print(name)
    print("observed exact three-choice P:",fmt(exact(a,b)))
    print("observed sham-guess difference, sham minus active:",fmt(diff(a,b)))
    print("observed sham-guess binary Fisher P:",fmt(exact(*binary(table))))
    full = list(product(*[[tuple(x+y for x,y in zip(r,d)) for d in allocations(n-sum(r))]
                          for r,n in zip(table,RANDOMIZED)]))
    assert len(full)==225
    direction = [diff(*t) for t in full]
    assert min(direction)==F(b[1],RANDOMIZED[1])-F(a[1]+RANDOMIZED[0]-sum(a),RANDOMIZED[0])
    assert max(direction)==F(b[1]+RANDOMIZED[1]-sum(b),RANDOMIZED[1])-F(a[1],RANDOMIZED[0])
    print("all completion differences:",limits(direction))
    print("all completion total variation distances:",limits([tv(*t) for t in full]))
    p3 = [exact(*t) for t in full]
    p2 = [exact(*binary(t)) for t in full]
    print("all completion exact three-choice P:",limits(p3))
    print("all completion binary Fisher P:",limits(p2))
    print("completions with P < .05 (descriptive):",sum(x<F(1,20) for x in p3),sum(x<F(1,20) for x in p2))
    if name=="caregivers":
        assert min(direction)==F(7,69) and max(direction)==F(75,161)
    else:
        assert min(direction)<0<max(direction)
    print()

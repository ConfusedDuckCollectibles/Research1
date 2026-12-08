#!/usr/bin/env python3
"""Replay the RHAPSODY public protocol using exact binomial arithmetic."""
from fractions import Fraction as Q
from math import comb, exp, log, sqrt

def direct(n, k, p):
    return sum((Q(comb(n, j)) * p**j * (1-p)**(n-j)
                for j in range(k+1)), Q(0))

def recurrence(n, k, p):
    # Polynomial coefficient recursion, independent of the closed-form sum.
    mass = [Q(1)]
    for _ in range(n):
        new = [Q(0)] * (len(mass)+1)
        for i, v in enumerate(mass):
            new[i] += (1-p)*v
            new[i+1] += p*v
        mass = new
    return sum(mass[:k+1], Q(0))

def cdf(n,k,p):
    a, b = direct(n,k,p), recurrence(n,k,p)
    assert a == b
    return a

def boundary(n, a):
    return max(k for k in range(-1,n+1) if direct(n,k,Q(15,100)) <= a)

def pct(a):
    return f"{100*float(a):.4f}%"

ps = [Q(20,100), Q(15,100), Q(10,100)]
for arm,n,k,alt,word in [
    ("15 fractions",52,4,Q(5,100),"planned denominator"),
    ("15 fractions",51,4,Q(5,100),"literal alternative in protocol"),
    ("25 fractions",26,1,Q(2,100),"planned denominator")]:
    print(arm,n,k,word,*(pct(cdf(n,k,p)) for p in ps+[alt]))
    for a in [Q(10,100),Q(5,100)]:
        g=boundary(n,a)
        print("   tail limit",pct(a),"allows",g,"events; power",pct(cdf(n,g,alt)))

for arm,n,k in [("15 treated",53,3),("25 treated",28,0),
                ("15 all events",54,4),("25 all events",30,2),
                ("15 treated plus one event",53,4),
                ("25 treated plus one event",28,1)]:
    tail=cdf(n,k,Q(15,100))
    lo,hi=Q(0),Q(1)
    for _ in range(55):
        md=(lo+hi)/2
        if direct(n,k,md) > Q(5,100): lo=md
        else: hi=md
    print(arm,n,k,"at 15%",pct(tail),"central 90% upper",pct((lo+hi)/2))

print("Logical randomized risk-difference range for three untreated outcomes:",
      pct(Q(3,54)-Q(2,30)), "to", pct(Q(4,54)))
a,b=.298,.353
sa=a*log(.466/.190)/(2*1.95996398454)
sb=b*log(.641/.194)/(2*1.95996398454)
d=a-b
w=1.95996398454*sqrt(sa*sa+sb*sb)
print("Approximate four-year DFS contrast and independent-arm delta interval:",
      *(pct(x) for x in (d,d-w,d+w)))

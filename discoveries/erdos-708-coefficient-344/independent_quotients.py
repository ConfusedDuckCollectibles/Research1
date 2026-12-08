"""Independently replay Lee's small-quotient count by integer trial division."""
from math import prod
def core(n):
    q=[]; p=2
    while p*p<=n:
        if n%p==0:
            power=1
            while n%p==0:n//=p;power*=p
            q.append(power)
        p+=1
    if n>1:q.append(n)
    return prod(sorted(q)[:-2]) if len(q)>=3 else 1
freq={}
for n in range(1,9881):
    x=core(n)
    if x>1:freq[x]=freq.get(x,0)+1
    suffix=0
    for u in sorted(freq,reverse=True):
        suffix+=freq[u]
        if n<9880:assert suffix<=n//u,(n,u,suffix)
        if (n,u)==(9880,3):assert suffix==3294 and n//u==3293
assert max(freq)<=256
print('Exact count checked for lengths 1 through 9879.')

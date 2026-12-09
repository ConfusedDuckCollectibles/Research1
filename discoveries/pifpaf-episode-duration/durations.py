"""Exact complete-label shuffle test on aggregate longest recorded episodes."""
from fractions import Fraction as F
from math import comb
from collections import defaultdict
from itertools import accumulate
T,C=102,104
N=T+C
tail_t=[51,35,27,10,9,8]; tail_c=[63,49,39,25,21,15]
labels=['30 s','1 h','6 h','1 d','2 d','7 d']
# Categories descend, with no qualifying episode as the last category.
def bins(x,n):
    down=x[::-1]
    return [down[0]]+[b-a for a,b in zip(down,down[1:])]+[n-x[0]]
bt,bc=bins(tail_t,T),bins(tail_c,C)
count=[a+b for a,b in zip(bt,bc)]
assert sum(count)==N
print('descending episode categories',bt,bc,'pooled',count)
# Z^2 for the hypergeometric variable X(cumulative group-one count).
def z2(x,K):
    return F((N*x-T*K)**2*(N-1), T*C*K*(N-K))
def difference(a,b):
    return 100*(F(a,T)-F(b,C))
def fisher(x,K):
    w=[comb(K,i)*comb(N-K,T-i) for i in range(max(0,T-(N-K)),min(K,T)+1)]
    p=comb(K,x)*comb(N-K,T-x)
    return F(sum(y for y in w if y<=p),comb(N,T))
zobs=[z2(x,x+y) for x,y in zip(tail_t,tail_c)]
for l,x,y in zip(labels,tail_t,tail_c):
    print(l,x,y,f'raw difference {float(difference(x,y)):.4f} pp; Fisher two-sided {float(fisher(x,x+y)):.6f}')
# This tests the sharp null on recorded categories under an unstratified
# hypothetical allocation; study was in fact stratified and censored.
def scan(which):
    cut=max(zobs[i] for i in which)
    safe={0:1};total=0
    for b,m in enumerate(count):
        total+=m
        next_=defaultdict(int)
        for last,w in safe.items():
            for x in range(min(m,T-last)+1):
                used=last+x
                if used+N-total<T:continue
                if b<6 and (5-b) in which and z2(used,total)>=cut:continue
                next_[used]+=w*comb(m,x)
        safe=next_
    return F(comb(N,T)-safe.get(T,0),comb(N,T))
print('exact two-sided max-|Z| sweep of 5 secondary cutoffs',float(scan(set(range(1,6)))))
print('exact two-sided max-|Z| sweep including primary cutoff',float(scan(set(range(6)))))
print('one-day binomial sensitivity with extra event(s) among censored intervention histories, none in control')
for k in range(9):
    print(k,f'{float(difference(10+k,25)):+.4f}',f'{float(fisher(10+k,35+k)):.6f}')
print('early & late recorder recurrence overlap (deduced from union)',37+51-57,45+63-72)

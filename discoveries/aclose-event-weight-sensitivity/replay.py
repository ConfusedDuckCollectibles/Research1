"""A-CLOSE aggregate overlap and severity-weight audit; Python 3 standard library."""
from collections import defaultdict
from fractions import Fraction as Q
from math import comb, sqrt
from statistics import NormalDist
from itertools import product

def cells(n, i, b, any_event):
    both = i+b-any_event
    return (n-any_event, any_event-i, any_event-b, both)

# Neither, bleeding alone, ischemic composite alone, both.
A=cells(1601,60,28,80)
B=cells(1602,26,65,81)
N=sum(A)+sum(B)
assert A==(1521,20,52,8) and B==(1521,55,16,10)
def expected(x,y):
    return Q(x,sum(A))-Q(y,sum(B))
delta=[expected(a,b) for a,b in zip(A,B)]

def score(r, rule):
    if rule=='higher weight':
        return (0,1,r,max(1,r))
    return (0,1,r,r+1)

def effect(scores):
    return sum(Q(s)*d for s,d in zip(scores,delta))

def exact(scores):
    """Two-sided complete-randomization sharp-null benchmark."""
    scaled=[int(Q(s)*12) for s in scores]
    assert all(Q(x,12)==s for x,s in zip(scaled,scores))
    pooled=defaultdict(lambda:[0,0])
    for s,a,b in zip(scaled,A,B):
        pooled[s][0]+=a+b
        pooled[s][1]+=a
    base=min(pooled)
    values=[v for v in pooled if v!=base]
    assert base==0
    n=sum(A)
    T=sum(v*pooled[v][0] for v in values)
    S=sum(v*pooled[v][1] for v in values)
    observed=abs(N*S-n*T)
    denominator=comb(N,n)
    numerator=total=0
    weights=[[comb(pooled[v][0],k) for k in range(pooled[v][0]+1)] for v in values]
    empty=[comb(pooled[0][0],n-j) for j in range(sum(pooled[v][0] for v in values)+1)]
    for options in product(*(range(len(a)) for a in weights)):
        w=empty[sum(options)]
        for ws,j in zip(weights,options): w*=ws[j]
        total+=w
        score_a=sum(v*j for v,j in zip(values,options))
        if abs(N*score_a-n*T)>=observed: numerator+=w
    assert total==denominator
    return numerator/denominator

def gaussian(scores):
    m=[];v=[]
    for cnt in (A,B):
        n=sum(cnt)
        u=sum(float(x)*y for x,y in zip(scores,cnt))/n
        m.append(u)
        v.append(sum((float(x)-u)**2*y for x,y in zip(scores,cnt))/(n*(n-1)))
    z=NormalDist().inv_cdf(.975); e=m[0]-m[1];w=z*sqrt(sum(v))
    return 100*e,100*(e-w),100*(e+w)

if __name__=='__main__':
    print('Clopidogrel monotherapy vs extended dual therapy:',A,B)
    for label,j in [('bleeding alone',1),('ischemic composite alone',2),('both',3)]:
        x=[int(i==j) for i in range(4)]
        print(label,'percent difference and CI',tuple(round(v,5) for v in gaussian(x)),f'exact p {exact(x):.7f}')
    for rule in ('higher weight','additive'):
        slope=effect(score(2,rule))-effect(score(1,rule))
        threshold=1-effect(score(1,rule))/slope
        print(rule,'sign reversal threshold =',threshold,f'= {float(threshold):.9f}')
        for r in map(Q,['1','1.25','1.5','2','3']):
            s=score(r,rule)
            print(str(r),tuple(round(v,5) for v in gaussian(s)),f'exact p {exact(s):.7f}')

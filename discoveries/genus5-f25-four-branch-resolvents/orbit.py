"""Independent Frobenius-orbit count filter using integer arithmetic."""
import collections
import re
import sys

def polynomial(N):
    e=[32,640,15392,391680]
    a=[1]
    for i in range(1,5):
        v=sum(a[i-j]*(N[j-1]-e[j-1]) for j in range(1,i+1))
        assert v%i==0
        a.append(v//i)
    a += [a[4-i]*25**i for i in range(1,5)]
    b=[0]*11
    for j,v in enumerate(a):
        for k,c in enumerate([1,6,25]):
            b[j+k]+=v*c
    return b

def counts(coeffs,n):
    g=len(coeffs)-1
    traces=[0]
    for j in range(1,n+1):
        if j<=g:
            t=-j*coeffs[j]-sum(coeffs[i]*traces[j-i] for i in range(1,j))
        else:
            t=-sum(coeffs[i]*traces[j-i] for i in range(1,g+1))
        traces.append(t)
    return [25**j+1-traces[j] for j in range(1,n+1)]

def classes(N,branch_rational,n=12):
    p=polynomial(N)
    es=counts([1,6,25],n)
    xs=counts(p,n)
    assert xs[:4]==list(N)
    lower=[]
    for j,(E,X) in enumerate(zip(es,xs),1):
        B=branch_rational if j%2 else 4
        y=X+8*(-5)**j
        x=X-4*B-24*(-5)**j
        if y%4 or x%12:
            return
        x,y=x//12,y//4
        current=[x,y,E-B-x-y]
        for k,row in enumerate(lower,1):
            if j%k:
                continue
            for g,num in enumerate(row):
                target=0 if (g==1 and (j//k)%2==0) or (g==2 and (j//k)%3==0) else g
                current[target]-=k*num
        if any(v<0 or v%j for v in current):
            return
        lower.append([v//j for v in current])
    return lower

def summary(fn):
    initial=collections.Counter()
    passed=collections.Counter()
    for line in open(fn):
        if not line.startswith('survivor '):
            continue
        N=tuple(map(int,re.search(r'counts (\d+) (\d+) (\d+) (\d+)',line).groups()))
        pts=[tuple(map(int,z)) for z in re.findall(r'(-?\d+),(-?\d+)',line)]
        assert len(pts)==4
        r=sum(all(s<25 for s in z) for z in pts)
        initial[N]+=1
        C=classes(N,r)
        if C:
            passed[(N,r)]+=1
    print('initial:',sum(initial.values()),'models;',len(initial),'quartic count sequences')
    print('after closed-place checks:',sum(passed.values()),'models;',len({x for x,r in passed}),'sequences')
    for (N,r),k in sorted(passed.items()):
        P=polynomial(N)
        print('survivors',N,'rational branches',r,'equations',k)
        print('WP',P,'degrees 1-4 Frobenius classes',classes(N,r)[:4])
    return initial,passed

if __name__=='__main__':
    x,y=summary(sys.argv[1])
    if len(sys.argv)>2:
        v,w=summary(sys.argv[2])
        assert x==v and y==w

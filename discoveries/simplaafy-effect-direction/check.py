from fractions import Fraction as F
from math import sqrt
ARM={
 'DAPT':(624,596,41,13,6,27),
 'NOAC':(620,603,31,13,4,16),
 'aspirin':(613,598,20,8,4,10)}
def den(x,shown,n):
    # shown is the one-decimal percent in tenths; boundary convention irrelevant here.
    return [d for d in range(x,n+1) if 2*abs(F(1000*x,d)-shown)<1]
dd=den(16,27,613); nn=den(5,9,620)
ratio=[F(16*n,5*d) for d in dd for n in nn]
print('aspirin/NOAC imaging ratio range using all rounded-rate denominator pairs:',
      float(min(ratio)),float(max(ratio)))
print('inverse of printed RR & confidence endpoints',1/.31,1/.84,1/.11)
assert min(ratio)>1
def nonbleed_simple(c,d,s,b):
    return max(d,s,c-b),min(c,d+s)
def nonbleed_enum(c,d,s,b):
    results=set()
    for overlap_ds in range(min(d,s)+1):
        nons=d+s-overlap_ds
        # Implied overlap between major bleeding and death-or-stroke, by the union.
        in_b=b+nons-c
        if not 0<=in_b<=min(nons,b):continue
        # Distribute B overlaps among the union's three disjoint cells.
        for both in range(overlap_ds+1):
            for d_only in range(d-overlap_ds+1):
                if 0<=in_b-both-d_only<=s-overlap_ds:
                    results.add(nons)
    return min(results),max(results)
def fm(x,n,y,m,d):
    # binomial score with the nuisance baseline rate constrained by p1-p0=d
    lo=max(0,-d)+1e-12;hi=min(1,1-d)-1e-12
    for _ in range(80):
        q=(hi+lo)/2;p=q+d
        derivative=x/p-(n-x)/(1-p)+y/q-(m-y)/(1-q)
        if derivative>0:lo=q
        else:hi=q
    q=(hi+lo)/2;p=q+d
    return (x/n-y/m-d)/sqrt(p*(1-p)/n+q*(1-q)/m)
def upper(x,n,y,m):
    lo=x/n-y/m;hi=.2
    for _ in range(70):
        d=(hi+lo)/2
        if fm(x,n,y,m,d)<-1.95996398454:hi=d
        else:lo=d
    return (lo+hi)/2
def wilson(x,n):
    p=x/n; a=1.95996398454**2/n
    m=(p+a/2)/(1+a); h=sqrt(a*(p*(1-p)+a/4))/(1+a)
    return m-h,m+h
def nw_upper(x,n,y,m):
    p=x/n;q=y/m
    return p-q+sqrt((wilson(x,n)[1]-p)**2+(q-wilson(y,m)[0])**2)
N,n,C,*comp=ARM['DAPT']
d1,d2=nonbleed_simple(C,*comp)
for k,(n0,n1,c,*sub) in ARM.items():
    aa=nonbleed_enum(c,*sub)
    assert aa==nonbleed_simple(c,*sub)
    print(k,'death or stroke feasible',aa)
    if k=='DAPT':continue
    a,b=aa
    print('non-bleeding RD range pp',100*float(F(a,n1)-F(d2,n)),100*float(F(b,n1)-F(d1,n)))
    print('largest post-hoc death/stroke score upper pp',100*upper(b,n1,d1,n))
    many=c+n0-n1
    alternatives=[fm(x,n0,y,N,.072) for x in range(c,many+1) for y in range(C,C+N-n+1)]
    assert max(alternatives)==fm(many,n0,C,N,.072)
    print('worst missing assignment: test score at original margin and upper bound pp',
          fm(many,n0,C,N,.072),100*upper(many,n0,C,N))
    print('independent Wilson/Newcombe upper pp',100*nw_upper(many,n0,C,N))

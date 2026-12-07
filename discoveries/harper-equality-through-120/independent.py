"""Check the same finite rank identities using lexicographic branch skipping.
Does not use the constraint-propagation descent in verify.py."""
from functools import cache
from bisect import bisect_right
from math import comb
import profiles as p
import sys
@cache
def profile(n,s):
    if s in (0,2**n):return s
    r=bisect_right(p.A(n),s)-1
    left=s-p.A(n)[r]
    shadow=0
    start=0
    for j in range(r):
        need=r-j-1
        for a in range(start,n-need):
            block=comb(n-a-1,need)
            if left<block:
                start=a+1
                break
            left-=block
            shadow+=comb(n-a-1,need+1)
            if left==0:return p.A(n)[r+1]+shadow
    return p.A(n)[r+1]+shadow
for n in range(1,11):
    for s in range(2**n+1):
        assert profile(n,s)==p.F(n,s)
p.F=profile
for n in range(int(sys.argv[1]),int(sys.argv[2])+1):
    h=p.H(n)
    S=[p.K0(n)+a for a in p.O[:8]]
    K=S+sorted(2**n+1-h-k for k in S)
    T=p.top(n,K)
    m=n-3
    k,q,b,r,l,u=T[0]
    assert T[1][0]==k+1 and T[2][:3]==(k+3,q+1,b)
    assert T[3][:3]==(k+4,q+1,b) and T[4]==(k+10,q+2,b+1,r+1,l,u)
    C=lambda s: p.pred(0,s//2,lambda c:profile(n-1,c)+c<=s)
    assert C(k+3)==C(k+1)+1
    assert K==sorted(set(K)) and K[-1]<=k+h
    # The two exact neighborhood pairs q->b and q'->b' enforce their
    # unique source count using just the adjacent-candidate inequalities.
    qq,bb=T[14][1:3]
    assert qq==2**m+1-q
    vals=[]
    for s,t in [(q,b),(qq,bb)]:
        c=p.pred(0,s//2,lambda x:profile(m-1,x)+x<=s)
        assert profile(m-1,s-c)+s-c<=t
        assert profile(m-1,s-c+1)+s-c+1>t
        vals.append(c)
    a,aa=vals
    assert a==q-1-2**(m-1)+aa
    assert profile(m-1,a+1)==q-a
    assert (h-1)+h-(h-9)-(h-2)==10
    print(n,"verified")

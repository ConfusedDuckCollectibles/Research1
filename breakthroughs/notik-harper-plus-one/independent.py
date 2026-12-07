"""Independent direct-prefix audit of the ten-bit certificate and its first four lifts.

Uses explicit neighborhoods and no lex-neighborhood or word-projection code
from check_certificate.py. This is a cross-check; the proof of prefix
invariance, rather than these larger test instances, gives unbounded n.
"""
from collections import Counter
from itertools import combinations
from math import comb

suffixes=("0101010100","0101010010","0101001100","0101001010",
          "0100110100","0100110010","0100101100","0100101010")

def ordered(n):
    return [sum(1<<(n-1-i) for i in z) for k in range(n+1)
            for z in combinations(range(n),k)]

def check(n, prefix):
    limit=1<<n
    H=sum(comb(j,j//2) for j in range(n))
    ordering={n-i:ordered(n-i) for i in range(5)}
    rank={m:{x:j+1 for j,x in enumerate(ordering[m])} for m in ordering}
    observed={m:[0] for m in ordering}
    for m,O in ordering.items():
        S=set()
        for z in O:
            S.add(z)
            S.update(z^(1<<j) for j in range(m))
            observed[m].append(len(S))
    F=lambda m,s:observed[m][s]
    lo=[rank[n][int(prefix+s,2)] for s in suffixes]
    assert [x-lo[0] for x in lo]==[0,1,3,4,10,11,13,14]
    K=lo+sorted(limit+1-k-H for k in lo)
    assert len(set(K))==16 and K==sorted(K) and K[-1]<=K[0]+H
    assert all(F(n,k)==k+H for k in K)

    def counts(m,s,bits):
        mm=(1<<bits)-1
        C=Counter(w&mm for w in ordering[m][:s])
        return tuple(C[i] for i in range(1<<bits))

    T=[]
    for i,k in enumerate(K):
        a,c=counts(n,k,1)
        assert counts(n,k+H,1)==(c+H,a)
        assert F(n-1,a)==c+H and F(n-1,c)<=a<=F(n-1,c+1)
        s0,s2,s1,s3=counts(n,k,2)
        e=i%2
        assert s1==s2+e
        u0=c+H-s0
        assert counts(n,k+H,2)==(u0,s0,s0,s1)
        assert F(n-2,s0)==u0 and F(n-2,s1)<=s0<=F(n-2,s1+1)
        if not e: assert F(n-2,s1+1)==s0
        p,d,ed,r,q,r1,r2,l=counts(n,k,3)
        assert q==d+1 and ed==d+e and r==r1==r2
        u=c+H-2*p-d-1
        assert counts(n,k+H,3)==(u,p,p,d+e,p,q,q,r)
        assert F(n-3,q)==p and F(n-3,p)==u
        T.append((q,p,r,l,u,c))
    q,p,r,l,u,c=T[0]
    assert T[2][5]==T[1][5]+1
    assert [t[:5] for t in T[:5]]==[(q,p,r,l,u),(q,p,r,l,u),
        (q+1,p,r,l,u),(q+1,p,r,l,u),(q+2,p+1,r+1,l,u)]
    m=n-3
    qr,pr=T[14][:2]
    assert qr==2**m+1-q
    for s,t in [(q,p),(qr,pr)]:
        b,a=counts(m,s,1)
        assert counts(m,t,1)==(t-b,b)
        assert F(m-1,b)==t-b and F(m-1,a)<=b==F(m-1,a+1)
    b,a=counts(m,q,1)
    assert counts(m,q-1,1)==(b-1,a)
    print(f"Dimension {n}: direct neighborhoods and all 16 cut identities agree.")

pre=""
for d in range(10,15):
    if d!=10: pre=("1" if d%2 else "0")+pre
    check(d,pre)

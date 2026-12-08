from itertools import combinations
from collections import Counter
q=32;n=5
def mul(a,b):
 c=0
 while b:
    if b&1:c^=a
    a<<=1
    if a&q:a^=0b100101
    b>>=1
 return c
def pw(a,k):
 o=1
 while k:
    if k&1:o=mul(o,a)
    a=mul(a,a);k>>=1
 return o
def tr(a):
 r=0
 for _ in range(5):r^=a;a=mul(a,a)
 assert r in [0,1];return r
def add_basis(vs):
 row={}
 for v in vs:
    while v:
        p=v.bit_length()-1
        if p not in row:row[p]=v;break
        v^=row[p]
 return row
def span(xs):
 S={0}
 for x in xs:S|={z^x for z in S}
 return frozenset(S)
P=[0]+[pw(x,28) for x in range(1,q)]
assert len(set(P))==q
I=[P.index(x) for x in range(q)]
A=[(x,pw(x,3)) for x in range(q)]
D={(a^b,c^d) for a,c in A for b,d in A if a!=b}
assert len(D)==496 and D=={(x,y) for x in range(1,q) for y in range(q) if tr(mul(P[x],y))}
assert len(add_basis([(x<<5)|y for x,y in A]))==10
for k in range(6):
 subs={span(S) for S in combinations(range(1,q),k)}
 subs={S for S in subs if len(S)==1<<k}
 types=[]
 for W in subs:
    X={I[w] for w in W}
    if all(len(add_basis(P[x^y] for y in X))==k for x in X):
        types.append(X)
 assert len(subs)==[1,31,155,155,31,1][k]
 assert len(types)==[1,31,0,0,0,1][k]
 print('rank',k,'spaces',len(subs),'eligible',len(types), 'ordered examples',sorted(map(sorted,types))[:6],flush=True)
 # A fiber is full in exactly one coset of its normal-annihilator.
 # Choose any representative x-specific y; project to k bits, or count
 # resulting functions on each anchored X via the constraint matrix.
 ranks=Counter();lin=Counter()
 for X in types:
    X=sorted(X);m=len(X)
    matrices=[sum(tr(mul(P[x^y],1<<t))*((1<<(5*i+t))|(1<<(5*j+t))) for t in range(5)) for i,x in enumerate(X) for j,y in enumerate(X) if i<j]
    R=add_basis(matrices)
    d=5*m-len(R)-(5-k)*m
    if k==5:assert len(R)==150
    ranks[d]+=1
    # Determine dimension of allowed affine map restrictions modulo fiber shifts.
    O=5*m
    L=[sum(((1<<t)<<(5*i)) for i,x in enumerate(X) if p==0 or x>>(p-1)&1) for p in range(6) for t in range(5)]
    ra=len(add_basis(sum(((r & v).bit_count()%2)<<i for i,r in enumerate(matrices)) for v in L))
    Lr=len(add_basis(L))
    W=[(h<<(5*i)) for i,x in enumerate(X) for h in range(1,q) if all(not tr(mul(P[x^y],h)) for y in X)]
    dlin=len(add_basis(L+W))-len(add_basis(W))-ra
    lin[(d,dlin)]+=1
 print('solutions exponent',ranks,'affine-classification pair',lin,flush=True)
# Explicit list of proposed k=1, k=2 and k=32 subgroup complements.
aa={x<<(5)|y for x,y in A}
LL={frozenset(range(q))}
for t in range(1,q):
    Z={y for y in range(q) if tr(mul(P[t],y))==0}
    LL.add(frozenset(Z|{(t<<5)|y for y in Z}))
for a in range(q):
    LL.add(frozenset((x<<5)|(mul(a,x)^mul(pw(a,16),pw(x,2))) for x in range(q)))
assert len(LL)==64
assert all(len(L)==32 and len({x^y for x in aa for y in L})==1024 for L in LL)
translated={frozenset(x^v for x in L) for L in LL for v in range(1024)}
assert len(translated)==2048
print('64 subgroups, 2048 affine complements, all literal XOR checks passed.')

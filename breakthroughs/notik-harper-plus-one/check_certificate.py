"""The dimension-ten word certificate. Never runs a larger-cube search."""
from itertools import combinations,product
from functools import cache
def key(w):return w.count('1'),w.translate(str.maketrans('01','10'))
@cache
def words(d):
 return sorted((''.join(w) for w in product('01',repeat=d)),key=key)
@cache
def ix(w):return words(len(w)).index(w)
def same_layer(a,b):
 assert a.count('1')==b.count('1'),(a,b)
 return True
def step(w,e):
 a=words(len(w))[ix(w)+e]
 same_layer(w,a)
 return a
def comp(w):return w.translate(str.maketrans('01','10'))
def N(w):
 # Largest word in the shadow; require the shadow to lie in a
 # same-prefix block as the current last layer.
 d=len(w);j=ix(w)
 while words(d)[j][-1]!='0':
  j-=1
  assert j>=0
 w0=words(d)[j]
 same_layer(w,w0)
 return w0[:-1]+'1'
def proj(w,pattern):
 # Last word on the fixed last bits, confined to the last layer.
 d=len(w);j=ix(w); a=len(pattern)
 while words(d)[j][-a:]!=pattern:
  j-=1
  assert j>=0
 v=words(d)[j]
 same_layer(w,v)
 return v[:-a]
def ge(a,b): assert key(a)>=key(b),(a,b)
def eq(a,b): assert a==b,(a,b)
def compare(J,S):return [proj(J,v)==proj(S,v) for v in ('0','1')]

d=10
H=274
k=288
O=[0,1,3,4,10,11,13,14]
lo=[words(d)[k+e-1] for e in O]
al=lo+sorted((comp(N(w)) for w in lo),key=key)
def test_one(i,W):
 Z=N(W)
 assert (Z==words(d)[ix(W)+H])
 a,c=proj(W,'0'),proj(W,'1')
 a0,c0=proj(Z,'0'),proj(Z,'1')
 eq(c0,a);eq(N(a),a0);ge(a,N(c));ge(N(step(c,1)),a)
 E=[proj(W,b) for b in ('00','10','01','11')]
 G=[proj(Z,b) for b in ('00','10','01','11')]
 s0,s1,s2,s3=E
 eq(s1,step(s2,1) if i%2 else s2)
 eq(G[1],s0);eq(G[2],s0);eq(G[3],s1)
 eq(N(s0),G[0]);ge(s0,N(s1));ge(N(step(s1,1)),s0)
 if not i%2:eq(N(step(s1,1)),s0)
 assert all(len(a)==d-2 for a in E+G)
 A=['000','100','010','001','110','101','011','111']
 E=[proj(W,b) for b in A];G=[proj(Z,b) for b in A]
 p,q,qe,dd,r,r1,r2,l=E
 eq(q,step(dd,1));eq(qe,q if i%2 else dd);eq(r,r1);eq(r,r2)
 eq(G[1],p);eq(G[2],p);eq(G[3],p);eq(G[4],q);eq(G[5],q);eq(G[6],qe);eq(G[7],r)
 u=G[0]
 eq(N(q),p);eq(N(p),u)
 return p,q,r,l,u
def certificate():
    LL=[test_one(i,w) for i,w in enumerate(al)]
    # Differences expressed as adjacency within the same suffix layer.
    for i in range(0,16,2): eq(step(al[i],1),al[i+1])
    eq(step(proj(al[1],'1'),1),proj(al[2],'1'))
    W0=al[0]; p,q,r,l,u=LL[0]
    for pos,nblock,diff in [(0,0,0),(1,0,1),(2,1,3),(3,1,4),(4,2,10)]:
        assert ix(al[pos])-ix(W0)==diff
        same_layer(al[pos],W0)
        qq=q
        for _ in range(nblock):qq=step(qq,1)
        eq(LL[pos][1],qq)
    for pp in LL[:4]:
        eq(pp[0],p);eq(pp[2],r);eq(pp[3],l);eq(pp[4],u)
    eq(LL[4][0],step(p,1))
    eq(LL[4][2],step(r,1));eq(LL[4][3],l);eq(LL[4][4],u)
    # Later low cuts use the forward prefix. Reflected ones use its complement.
    for j,w in enumerate(lo):
        eq(comp(N(w)),al[15-j]);eq(N(al[15-j]),comp(w))
    assert ix(lo[-1])<ix(al[8]) and ix(al[-1])<=ix(N(lo[0]))
    qp,pp=LL[14][1],LL[14][0]
    eq(qp,comp(q))
    assert q.endswith("0")
    for q0,p0 in [(q,p),(qp,pp)]:
        a,b=proj(q0,'1'),proj(q0,'0')
        eq(proj(p0,'1'),b)
        eq(N(b),proj(p0,'0'))
        ge(b,N(a));eq(N(step(a,1)),b)
    print("All 16 fixed-suffix cuts and all local same-layer identities verified.")
if __name__=="__main__": certificate()

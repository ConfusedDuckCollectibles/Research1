"""Verify every high-score record and confirm exhaustive branch totals."""
import sys,collections
p=101
F=[35,1,0,1]
squares={y*y%p for y in range(1,p)}
def P(z):
    z=[v%p for v in z]
    while z and not z[-1]: z.pop()
    return z
def plus(x,y,k=1):
    a=list(x)+[0]*max(0,len(y)-len(x))
    for j,z in enumerate(y):a[j]+=k*z
    return P(a)
def times(x,y):
    if not x or not y:return []
    a=[0]*(len(x)+len(y)-1)
    for i,u in enumerate(x):
        for j,v in enumerate(y):a[i+j]+=u*v
    return P(a)
def divmodp(x,y):
    assert y
    q=[0]*max(0,len(x)-len(y)+1)
    while len(x)>=len(y):
        j=len(x)-len(y); z=x[-1]*pow(y[-1],-1,p)%p
        q[j]=z; x=plus(x,[0]*j+y,-z)
    return P(q),x
def gcd(x,y):
    while y:x,y=y,divmodp(x,y)[1]
    return P(z*pow(x[-1],-1,p) for z in x) if x else []
def sf(x):
    return len(gcd(x,P(i*x[i] for i in range(1,len(x)))))==1
def val(q,x):
    h=0
    for v in q[::-1]:h=(h*x+v)%p
    return h
def chi(y):
    return 0 if y%p==0 else 1 if y%p in squares else -1
def good(A,B):
    # The effective branch section is reduced on E, not necessarily on P1.
    if not B:return len(A)==4 and sf(A) and gcd(A,F)==[1]
    N=plus(times(A,A),times(F,times(B,B)),-1)
    if not N or (len(A)<4 and len(B)<2):return False
    G=gcd(A,B); q,r=divmodp(N,times(G,G));assert not r
    return sf(q) and gcd(q,G)==[1] and gcd(G,F)==[1]
data=collections.Counter()
for x in range(p):
    for y in range(p):
        if (y*y-val(F,x))%p==0:data[x,y]+=1
assert len(data)==120
hist=collections.Counter(); valid=collections.Counter(); best=0
done={};hits=collections.Counter();seen=set()
for l in open(sys.argv[1]):
    t=l.split()
    if t[0]=="DONE":
        i=int(t[2]);assert i not in done
        done[i]=(int(t[4]),int(t[6])); continue
    assert t[0]=="HIT"
    i,a3,a2,a1,a0,T=map(int,t[2:3]+t[4:8]+t[9:10])
    assert (i,a3,a2,a1,a0) not in seen
    seen.add((i,a3,a2,a1,a0)); hits[i]+=1
    A=P([a0,a1,a2,a3]);B=([i,1] if i<101 else [1] if i==101 else [])
    M=sum(chi(val(A,x)+val(B,x)*y) for x,y in data)+chi(a3)
    assert T==M and abs(T)>=50
    hist[abs(T)]+=1
    if good(A,B):
        valid[abs(T)]+=1
        if abs(T)>best:
            best=abs(T)
            print("new maximum",121+best,"B",B,"A",A,"twist" if T<0 else "untwisted")
assert set(done)==set(range(103))
for i,(n,h) in done.items():
    assert h==hits[i]
    assert n==(51 if i<101 else 50 if i==101 else 1)*101**2
print("total candidate sections",sum(d[0] for d in done.values())*101)
print("high-score",sorted(hist.items()))
print("valid branch",sorted(valid.items()))
print("max",121+best)

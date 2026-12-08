# Independent maximum-clique replay for representative L=16421.
# Boolean values in B encoded as low four bits.
B=[0,27,39,57,77,84,107,119,139,152,172,186,206,223,232,252]
L=16421
def twist(x):
    return __import__('functools').reduce(int.__xor__,((L>>(4*i))&15 for i in range(4) if x>>i&1),0)
A=B+[256+(v^twist(x)) for x,v in enumerate(B)]
V=[u for u in range(1,512) if sum((-1)**((u&v).bit_count()&1) for v in A)]
S=set(V)
N=[sum(1<<j for j,v in enumerate(V) if (u^v) in S) for u in V]
def ids(p):
    while p:
        b=p&-p
        yield b.bit_length()-1
        p^=b
best=0
def bk(p,x,k):
    global best
    if k+p.bit_count()<=best:return
    if not p:
        if not x:best=max(best,k)
        return
    v=max(ids(p|x),key=lambda j:(p&N[j]).bit_count())
    for u in ids(p&~N[v]):
        b=1<<u
        bk(p&N[u],x&N[u],k+1)
        p^=b
        x|=b
bk((1<<len(V))-1,0,0)
assert len(V)==216 and best+1==10,(len(V),best)
print('L=16421: maximum support clique',best+1)

def mul(x,y):
    z=0
    for i in range(5):
        if y>>i&1:z^=x<<i
    for i in range(8,4,-1):
        if z>>i&1:z^=37<<(i-5)
    return z
def power(x,n):
    r=1
    for k in range(n):r=mul(r,x)
    return r
def tr(x):return x^power(x,2)^power(x,4)^power(x,8)^power(x,16)
def span(S):
    a={0}
    for s in S:a|={s^x for x in a}
    return frozenset(a)
Q=range(32)
phi=[0]+[power(i,28) for i in range(1,32)]
rev=[phi.index(i) for i in Q]
sp={frozenset({0})}
by=[sp]
for d in range(5):
    sp={W|frozenset(x^v for x in W) for W in sp for v in Q if v not in W}
    by.append(sp)
for k in (2,3,4):
    reps={min(tuple(sorted(mul(c,w) for w in W)) for c in range(1,32)) for W in by[k]}
    for W in sorted(reps):
        X=sorted(rev[w] for w in W)
        w=next(x for x in X if len(span(phi[x^y] for y in X))>1<<k)
        print(k,','.join(map(str,W)),w,len(span(phi[w^y] for y in X)))

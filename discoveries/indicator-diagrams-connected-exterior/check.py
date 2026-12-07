"""Exact polygon checks for the connected-exterior criterion."""
from fractions import Fraction as Q
from itertools import combinations

A=[(1,i,i*i) for i in range(1,7)]
O=(Q(0),Q(0))
def cross(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def hull(points):
    v=sorted(set(points))
    if len(v)<2: return v
    def half(w):
        h=[]
        for p in w:
            while len(h)>=2 and cross(h[-2],h[-1],p)<=0: h.pop()
            h.append(p)
        return h[:-1]
    return half(v)+half(v[::-1])
def edges(v):
    return zip(v,v[1:]+v[:1])
def in_poly(p,v):
    if len(v)==1: return p==v[0]
    if len(v)==2:
        return cross(*v,p)==0 and all(min(v[0][i],v[1][i])<=p[i]<=max(v[0][i],v[1][i]) for i in (0,1))
    return all(cross(a,b,p)>=0 for a,b in edges(v))
def clip(v,a,b,c):
    value=lambda p:a*p[0]+b*p[1]-c
    out=[p for p in v if value(p)<=0]
    for p,q in edges(v):
        u,w=value(p),value(q)
        if u*w<0: out.append(tuple(Q(w*x-u*y,w-u) for x,y in zip(p,q)))
    return hull(out)
def rank(v):
    w=[[Q(x) for x in row] for row in v]
    d=0
    for j in range(3):
        pivot=next((i for i in range(d,len(w)) if w[i][j]),None)
        if pivot is None: continue
        w[d],w[pivot]=w[pivot],w[d]
        for i in range(d+1,len(w)):
            f=w[i][j]/w[d][j]
            w[i]=[x-f*y for x,y in zip(w[i],w[d])]
        d+=1
    return d
def missing(p,diagrams):
    return [i for i,k in enumerate(diagrams) if not in_poly(p,k)]
def obstruction(diagrams):
    issues=[]
    for i,v in enumerate(diagrams):
        for p in v:
            b=missing(p,diagrams)
            old=[A[j] for j in b]
            if rank(old+[A[i]])==rank(old): issues.append((i,p,b))
            # Independently, general position implies an obstruction iff at least three rows are absent.
            assert (len(b)>=3)==(rank(old+[A[i]])==rank(old))
    return issues
P=hull([(Q(x),Q(y)) for x in (-1,1) for y in (-1,1)])
p=(Q(1,2),Q(0))
bad=[clip(P,1,1,0),clip(P,1,1,Q(1,4)),clip(P,1,-1,0),
     hull([O,(Q(1),Q(1)),p]),clip(P,-1,1,0),P]
assert len({tuple(k) for k in bad})==6
assert all(in_poly(O,k) for k in bad)
assert all(rank([A[j] for j in ids])==3 for ids in combinations(range(6),3))
assert all(hull([p for j in ids for p in bad[j]])==P for ids in combinations(range(6),3))
assert (3,p,[0,1,2]) in obstruction(bad)
print('Infeasible: every triple spans and has full joint hull; K4 vertex (1/2,0) misses K1,K2,K3.')
poles=[(O,(1,0,0)),((Q(1),Q(0)),(2,-3,1)),((Q(0),Q(1)),(12,-7,1))]
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
good=[hull([p for p,c in poles if dot(a,c)]) for a in A]
assert all(in_poly(O,k) for k in good)
assert not obstruction(good)
assert [i+1 for i,a in enumerate(A) if not dot(a,poles[1][1])]==[1,2]
assert [i+1 for i,a in enumerate(A) if not dot(a,poles[2][1])]==[3,4]
print('Feasible: three explicit residue columns give all six target hulls exactly.')

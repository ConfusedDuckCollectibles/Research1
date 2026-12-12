#!/usr/bin/env python3
"""Independent joint-table optimization and magnitude sensitivity."""
from itertools import product
import numpy as np
from scipy.optimize import linprog,brentq
from check import direction,exact_bounds,helpful_cutoff,loss,arm,mixture,bench,F,net
def joint(h,w,k):
    cells=list(product((-1,0,1),(-1,0,1),(0,1)))
    # Row: response when suggestion is helpful; column: response when counterproductive.
    matrix=np.array([[u==x for u,v,t in cells] for x in (-1,0,1)]+
                    [[v==x for u,v,t in cells] for x in (-1,0,1)]+
                    [[t for u,v,t in cells]],dtype=float)
    limits=[h[x] for x in (-1,0,1)]+[w[x] for x in (-1,0,1)]+[k]
    value=np.array([u if t else v for u,v,t in cells],dtype=float)
    z1=linprog(value,A_eq=matrix,b_eq=limits,bounds=(0,None),method='highs')
    z2=linprog(-value,A_eq=matrix,b_eq=limits,bounds=(0,None),method='highs')
    assert z1.success and z2.success
    # An integral optimizer is observed for every finite corner tested.
    assert np.allclose(z1.x,np.rint(z1.x)) and np.allclose(z2.x,np.rint(z2.x))
    return round(z1.fun),round(-z2.fun)
q=F(266,771)
for s in ("lab","direct","hedged"):
    for n in range(275):
        a=joint(direction('off','helpful',s),direction('off','counterproductive',s),n)
        assert a==exact_bounds(s,n)
    print(s,"all 275 possible helpful counts independently checked")
    for b in ('keep','fresh'):
        r=brentq(lambda h:float(mixture(s,q,F(str(h)))-bench(q,b)),-1,3)
        assert abs(r-float(helpful_cutoff(s,q,b)))<1e-11
    print(s,"root check at fresh benchmark",float(helpful_cutoff(s,q,'fresh')))
N=505
H=direction('near','counterproductive','hedged')[-1]
D=direction('near','counterproductive','direct')[-1]
for w,l in [(D,322),(direction('near','neutral','neutral')[-1],85),(direction('near','fresh','fresh')[-1],0)]:
    c=list(product((0,1),repeat=2))
    a=np.array([[1 for x,y in c],[x for x,y in c],[y for x,y in c]])
    sol=linprog([x*y for x,y in c],A_eq=a,b_eq=[N,H,w],bounds=(0,None),method='highs')
    assert sol.success and round(sol.fun)==l
print('pair intersections checked by an independent two-by-two LP')
# Deterministic sensitivity, no joint confidence interpretation. Public Table 2 marginal limits.
CIs={
 'lab':[(20.5,24.8),(95.6,130.9),(54.9,76.9)],
 'direct':[(22,26),(107.7,143.1),(31.6,42.3)],
 'hedged':[(22.6,26.8),(109.3,144.1),(31.6,42.5)]
}
for s,bnds in CIs.items():
    ranges=product(*bnds,(3.5,5.0),(67.6,88.1))
    def c(x,y,z,b1,b2):
        assert y>z
        return ((1-float(q))*(x-b1)+float(q)*(y-b2))/(float(q)*(y-z))
    k=[c(*r) for r in ranges]
    print(s,'non-inferential marginal-endpoint corner span',f'{100*min(k):.2f}% to {100*max(k):.2f}%')

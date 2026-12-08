"""Combine the three adjacent zero-cost tail arcs with the two initial arcs."""
from fractions import Fraction as Q
from pathlib import Path
from durable_cells import seed
c,h,k=Q(86,25),Q(25649,25000),9880
rows={(z['lo'],z['hi']):z for f in ('fresh-base.log','fresh-base-tail.log') for z in seed(f,c,h,k)}
def row(a,b,blocks):
    selected=[rows[t] for t in blocks]
    C,R,N=sum(Q(z['C']) for z in selected),sum(Q(z['R']) for z in selected),sum(z['n'] for z in selected)
    assert [(t['lo'],t['hi']) for t in selected]==blocks
    assert (blocks[0][0],blocks[-1][1])==(a,b) and all(x[1]==y[0] for x,y in zip(blocks,blocks[1:]))
    return f'RESULT {c} {h} {a} {b} {C} {R} {N} {float(C)} {float(R)}'
lines=[row(0,25,[(0,25)]),row(25,45,[(25,45)]),row(67,100,[(67,78),(78,89),(89,100)])]
Path('fresh-base-stitched.log').write_text('\n'.join(lines)+'\n')

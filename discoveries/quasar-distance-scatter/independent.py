"""Independent catalogue-only check using rounded Table 4 coefficients."""
import argparse
import csv
import math
from pathlib import Path

p=argparse.ArgumentParser()
p.add_argument('vizier_tsv',type=Path)
args=p.parse_args()
lines=(x for x in args.vizier_tsv.open() if x.strip() and not x.startswith('#'))
rows=csv.DictReader(lines,delimiter='\t')
next(rows);next(rows) # Units and VizieR separator.
gamma,beta,alpha,delta=.592,8.36,.472,.232
scale=2*(gamma-1)
J=[]
for row in rows:
    z,X,U,eX,eU=[float(row[k]) for k in ('z','logFX','logFUV','e_logFX','e_logFUV')]
    step=z/512
    ys=[1/math.sqrt(.3*(1+j*step)**3+.7) for j in range(513)]
    I=step/3*(ys[0]+ys[-1]+4*math.fsum(ys[1:-1:2])+2*math.fsum(ys[2:-1:2]))
    d=math.log10((1+z)*299792.458/70*I*3.085677581491367e24)
    r=(X-gamma*U-beta-(gamma-1)*math.log10(4*math.pi)-alpha*math.log10(1+z))/scale-d
    v=(eX**2+gamma**2*eU**2)/scale**2
    J.append((r*r/delta**2,r*r/v,r*r/(v+delta**2),r*r/(v+(delta/scale)**2)))
assert len(J)==2421
q=[math.fsum(j)/len(J) for j in zip(*J)]
assert 1.50<q[0]<1.53 and .92<q[3]<.95 and 1.34<q[2]<1.38
print('Rounded table coefficients, no PDF markers:')
print('Intrinsic-only %.6f; measurement-only %.6f; conditional Eq. 38 %.6f; converted conditional %.6f.' % tuple(q))
# Variance conversion directly from forward Gaussian quadratic:
for u,v in [(7/13,3/11),(.014,.23)]:
    k=scale
    ld=lambda x,sd:-.5*(x/sd)**2-math.log(sd)
    assert abs((ld(u/k,v/abs(k))-ld(u,v))-math.log(abs(k)))<1e-10

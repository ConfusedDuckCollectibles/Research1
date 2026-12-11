#!/usr/bin/env python3
"""Independent continuous response-type optimization and count-cell verification."""
import csv
import itertools as it
import numpy as np
from pathlib import Path
from scipy.optimize import linprog

rows=list(csv.DictReader(Path(__file__).with_name('data.csv').open()))
assert [(r['trial'],r['arm']) for r in rows]==[('CHILL-ART','cooling'),('CHILL-ART','room_temperature'),('FOCUS','cooling'),('FOCUS','no_infusion')]
n,y,m,r=map(lambda key:[int(x[key]) for x in rows],
            ('randomized','independent_90d','missing_90d','reperfused'))
# Every possible joint response type: success under control/cooling, and independence under control/cooling.
S=list(it.product((0,1),repeat=4))
M=np.array([[1, *j] for j in S]).T
same=np.array([a and b for a,b,c,d in S])
gain_without=np.array([d>c and b<=a for a,b,c,d in S])
loss=np.array([a>b for a,b,c,d in S])
sgain=np.array([(d-c) if a and b else 0 for a,b,c,d in S])
equal_r_changed_y=[(0,0) if a==b and c!=d else (0,None) for a,b,c,d in S]
rep_benefit_only=[(0,0) if (a==b and c!=d) or (b-a)*(d-c)<0 else (0,None) for a,b,c,d in S]
def solve(c,d,bounds=None):
    z=linprog(c,A_eq=M,b_eq=d,bounds=bounds or (0,None),method='highs')
    return z
def joint_tables(nn,nn_y,nn_r,nn_s):
    # Four ordinary observed cells (R,Y); four more freely vary as selected counts within each.
    out=set()
    for ry in range(nn+1):
        cells=(ry,nn_r-ry,nn_y-ry,nn-nn_r-nn_y+ry)
        if min(cells)<0:continue
        for sy in range(cells[0]+1):
            if 0<=nn_s-sy<=cells[1]:out.add(sy)
    return out
for t,c in ((0,1),(2,3)):
    for i in range(m[t]+1):
        R0,R1,Y0,Y1=r[c]/n[c],r[t]/n[t],y[c]/n[c],(y[t]+i)/n[t]
        delta=Y1-Y0
        D=[1,R0,R1,Y0,Y1]
        # Independently solve no-assumption gain bound and pure-R explanation cost.
        g=solve(gain_without,D);l=solve(loss,D,equal_r_changed_y)
        assert g.success and l.success
        assert np.isclose(g.fun,delta-(1-R0))
        assert np.isclose(l.fun,max(0.0,R0-R1,(delta-(R1-R0))/2))
        assert not solve(np.zeros(16),D,rep_benefit_only).success
        # Charnes-Cooper: rescale profile weights by inverse mass of always-success
        # then enforce rescaled mass of this stratum = 1.
        C=np.vstack((np.column_stack((M,-np.array(D))),np.r_[same,0]))
        B=np.r_[np.zeros(5),1.]
        z=linprog(np.r_[sgain,0],A_eq=C,b_eq=B,bounds=(0,None),method='highs')
        w=linprog(np.r_[-sgain,0],A_eq=C,b_eq=B,bounds=(0,None),method='highs')
        assert z.success and w.success
        q=R1+R0-1
        assert np.isclose(z.fun,(delta-(1-q))/q)
        assert np.isclose(-w.fun,(delta+(1-q))/q)
        A=joint_tables(n[t],y[t]+i,r[t],r[t]);B0=joint_tables(n[c],y[c],r[c],r[c])
        print(rows[t]['trial'],i,'LP checks:',g.fun,l.fun,z.fun,-w.fun,
              'observed exits:',min(A)/r[t]-max(B0)/r[c],max(A)/r[t]-min(B0)/r[c])
U,V=joint_tables(130,66,120,114),joint_tables(128,60,126,120)
assert (min(U),max(U),min(V),max(V))==(50,66,52,60)
assert 57 in U and 60 in V and np.isclose(57/114,60/120)
print('FOCUS equal 50% in selected subset is feasible; sharp ends: ',min(U)/114-max(V)/120,max(U)/114-min(V)/120)

"""Independent integer feasibility check with two arms and two baseline strata.
Requires Python, NumPy, SciPy >= 1.9. All margins come from the sources in the note.
"""
from itertools import product
import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint

# Randomized arm totals: n,D,S,disabling,D|disabling,H,A,H|A,D|S|H|A,F,D|S|F.
ARMS = [
    [455,38,19,8,44,94,2,95,122,15,62],
    [446,41,30,13,50,107,116,186,202,44,95],
]
# Pooled baseline strata: n,D,S,F,disabling,D|F,D|S|F.
STRATA = [[636,49,25,33,11,71,92], [265,30,24,26,10,48,65]]

def check(nested, stratum_constraints):
    cells = [
        c for c in product(range(2), repeat=8)
        if c[4] <= c[3] and (not nested or c[7] <= c[5])
    ]
    def margins(g,k,d,s,b,h,a,f):
        arm = [1,d,s,b,d|b,h,a,h|a,d|s|h|a,f,d|s|f]
        strata = [1,d,s,f,b,d|f,d|s|f]
        arr = arm if g==0 else [0]*11
        arr += arm if g==1 else [0]*11
        if stratum_constraints:
            arr += strata if k==0 else [0]*7
            arr += strata if k==1 else [0]*7
        return arr
    A = np.array([margins(*c) for c in cells]).T
    rhs = np.ravel(ARMS).tolist()
    if stratum_constraints: rhs += np.ravel(STRATA).tolist()
    obj = np.array([(d|s|h)*((-1)**g) for g,k,d,s,b,h,a,f in cells],float)
    obj *= np.array([446 if c[0]==0 else 455 for c in cells])
    out=[]
    for j in (1,-1):
        r=milp(j*obj,integrality=np.ones(len(cells)),bounds=Bounds(0,np.inf),
               constraints=LinearConstraint(A,rhs,rhs))
        assert r.success, r.message
        sol=np.rint(r.x).astype(int)
        assert np.all(sol>=0) and np.array_equal(A@sol,rhs)
        counts=[sum(i*(c[2]|c[3]|c[5]) for c,i in zip(cells,sol) if c[0]==g) for g in (0,1)]
        out.append(counts)
    expect=[[121,158 if nested else 174],[122,123]]
    assert out==expect,(nested,stratum_constraints,out)
    return out

if __name__ == "__main__":
    for nested in (False,True):
        for with_strata in (False,True):
            out=check(nested,with_strata)
            print(nested, with_strata, out, [round((e/455-c/446)*100,6) for e,c in out])

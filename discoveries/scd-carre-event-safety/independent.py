"""Independent integer between-category allocation check, SciPy MILP."""
from itertools import product
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

def range_counts(n, f, observed):
    cells=np.array(list(product((0,1),repeat=len(observed)+1)))
    sums=np.vstack([np.ones(len(cells)),cells.T])
    rhs=np.array([n,f,*observed])
    score=(cells[:,0]*(cells[:,1:].sum(axis=1)==0)).astype(float)
    got=[]
    for objective in (score,-score):
        r=milp(objective,integrality=np.ones(len(cells)),
               bounds=Bounds(np.zeros(len(cells)),np.repeat(n,len(cells))),
               constraints=LinearConstraint(sums,rhs,rhs))
        assert r.success and np.max(abs(sums@np.rint(r.x)-rhs)) < 1e-10
        got.append(int(np.rint(score@r.x)))
    return tuple(got)

rows=[([3,4],[0,1],(33,40),(21,22)),([3,4,10],[0,1,3],(23,40),(18,22)),([3,4,10,15],[0,1,3,8],(8,40),(10,22))]
for harmsT,harmsC,a,b in rows:
    t=range_counts(86,40,harmsT)
    c=range_counts(87,22,harmsC)
    assert (t,c)==(a,b)
    print(t,c)

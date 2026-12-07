"""Linear amplitude profiling and center/width grid, independent of least_squares."""
import sys, numpy as np
from scipy.linalg import cholesky,solve_triangular
a=np.genfromtxt(sys.argv[1],delimiter=",",names=True,dtype=None,encoding=None)
mu=np.arange(422,441,.025)
sigma=np.arange(7,21,.025)
for R,want in [((0,0),9.3291),((.25361,.32729),5.63326)]:
    profiles=[]; sep=[]
    for i,(name,noise) in enumerate((("VLA",.43),("FAST",.92))):
        v=a["vel"][a["instrument"]==name]
        y=a["flux"][a["instrument"]==name]
        idx=np.arange(len(v))
        L=cholesky(noise**2*R[i]**abs(idx[:,None]-idx),lower=True)
        y=solve_triangular(L,y,lower=True)
        out=[]
        for u in mu:
            g=np.exp(-.5*((v[:,None]-u)/sigma)**2)
            g=solve_triangular(L,g,lower=True)
            A=np.maximum(g.T@y,0)
            S=y@y-A**2/np.sum(g*g,axis=0)
            out.append(S.min())
        profiles.append(np.array(out))
        sep.append(mu[np.argmin(out)])
    d=(profiles[0]+profiles[1]).min()-sum(z.min() for z in profiles)
    assert abs(d-want)<.01
    print(R, "centers",*[round(x,3) for x in sep],"delta chi2",round(d,5))

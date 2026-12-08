"""Independent Fenchel dual in six dimensions; continuous recheck of candidates."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
from scipy.special import expit
from profile import base,lo,z0,S,fid,mu,M,V,kern
x,w=np.polynomial.legendre.leggauss(24)
h=.25
nodes=((z0[:-1]+z0[1:])/2)[:,None]+x*h/2
nodes=np.ravel(nodes)
wt=np.tile(w*h/2,len(z0)-1)
Sg=np.column_stack([np.interp(nodes,z0,S[:,j])/24 for j in range(5)])
K=kern(nodes)
s0=-(Sg.T@(wt*np.interp(nodes,z0,fid))+mu)
for t in (.075,.087,.09,.096):
    # Scale Lagrange multiplier to improve conditioning.
    P=np.column_stack([2*Sg,-1000*K])
    C=np.r_[2*s0,1000*(t-lo)]
    def d(z,e=0):
        T=P@z
        low=((T<0) if e==0 else expit(-T/e))*wt*base
        hinge=low@T if e==0 else -e*base*(wt@np.logaddexp(0,-T/e))
        value=C@z-z[:5]@V@z[:5]+hinge
        j=C+P.T@low
        j[:5]-=2*V@z[:5]
        return -value,-j
    z=np.zeros(6)
    for e in (.15,.03,.005,.001,.0002):
        z=minimize(d,z,args=(e,),jac=True,method='L-BFGS-B',options=dict(ftol=2e-13,gtol=1e-8,maxiter=2000)).x
    q,l=z[:5],1000*z[5]
    a=lambda z:2*np.interp(z,z0,S@q)/24
    masks=quad(lambda z:min(a(z)-l*kern(z),0),6,30,points=z0[1:-1],limit=800,epsabs=1e-10)[0]
    # Recompute the normalization in another quadrature too.
    ff=quad(lambda z:a(z)*np.interp(z,z0,fid),6,30,points=z0[1:-1],limit=600,epsabs=1e-10)[0]
    L=-ff-2*q@mu-q@V@q+l*(t-lo)+base*masks
    print('tau, continuous lower chi2, lambda:',t,L,l,flush=True)
    print('dual coordinates',*z,flush=True)
    assert l>0 and abs(-d(z)[0]-L)<.003

"""Independent Poisson objective and optimizer; check half-width bin spacing."""
from math import sqrt,log
import numpy as np
from scipy.special import ndtr,xlogy
from scipy.optimize import minimize,brentq
C=299792.458
B=1.7
SIGD=np.hypot(4.5/(2*np.sqrt(2*log(2))),3516*70/C)
SIGA=np.hypot(4.5/(2*np.sqrt(2*log(2))),3510.5*150/C)

def study(step):
    e=np.linspace(-40,40,int(80/step)+1)
    x=(e[:-1]+e[1:])/2
    def line(c,s):return np.diff(ndtr((e-c)/s))
    base=np.column_stack([np.full(len(x),step),step*x/40])
    sig=line(0,SIGD)
    def atomic(g):
        f=lambda c:line(c+g,SIGA)
        return np.column_stack([f(-5.5),(f(-8.3)+2*f(-7.2))/3,f(-43.7),f(-23),f(-19.5)])
    # Reparameterize continuum with its nonnegative left/right endpoint
    # levels. Do not constrain each bin via a separate penalty.
    def q(true,D):
        nd=D.shape[1]
        init=np.r_[B,B,np.ones(nd-2)*.1]
        A=D.copy()
        A[:,:2]=np.column_stack([(D[:,0]-D[:,1])/2,(D[:,0]+D[:,1])/2])
        def score(z):
            y=A@z
            return 2*sum(xlogy(true,true/y)+y-true)
        def grad(z):return 2*((1-true/(A@z))@A)
        fit=minimize(score,init,jac=grad,method="SLSQP",
                     bounds=[(.005,None),(.005,None)]+[(0,None)]*(nd-2),
                     options={"ftol":1e-12,"maxiter":300})
        assert fit.success
        return fit.fun
    s=brentq(lambda a:q(B*step+a*sig,base)-4.75**2,1,80)
    yy=B*(step+atomic(0)@np.array([1,1/3,1/5,1/5,1/5]))+s*sig
    r=sqrt(q(yy,np.column_stack([base,atomic(0)])))
    scan=np.linspace(-1,1,101)
    k=sqrt(min(q(yy,np.column_stack([base,atomic(t)])) for t in scan))
    print(step,round(s,4),round(r,4),round(k,4))
    assert abs(r-4.568)<.006
    assert abs(k-4.218)<.006
for step in (.25,.125):
    study(step)

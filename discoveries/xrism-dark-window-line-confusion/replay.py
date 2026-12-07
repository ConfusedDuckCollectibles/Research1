"""Synthetic Resolve design sensitivity; no XRISM events read."""
from math import sqrt, log
import numpy as np
from scipy.optimize import minimize,brentq,minimize_scalar
from scipy.special import ndtr
C=299792.458
DEF_B=1.7  # counts/eV/Ms, illustrative dark-window continuum near 3.5 keV
REF_Z=4.75
FWHM=4.5
SIG_SYS=FWHM/(2*sqrt(2*log(2)))
width=lambda e,v:sqrt(SIG_SYS**2+(e*v/C)**2)
DM=3516.
offset=-DM
W=3510.5+offset
CL=(3507.7+offset,3508.8+offset)
OTH=np.array([3472.3,3493.0,3496.5])+offset
SIG=width(DM,70)
EDGES=np.arange(-40,40.0001,.25)
D=np.diff(EDGES)
M=(EDGES[:-1]+EDGES[1:])/2
CONT=np.column_stack([D,D*M/40.])
def g(mu,s,e=EDGES):
    return np.diff(ndtr((e-mu)/s))
def fg(shift,v,s=None):
    s=width(3510.5,v) if s is None else s
    G=lambda m:g(m+shift,s)
    return np.column_stack([G(W),(G(CL[0])+2*G(CL[1]))/3,*[G(o) for o in OTH]])
signal=g(0,SIG)
def fit(mu,background,design,npos):
    init=np.r_[background,0,np.zeros(npos)]
    def dev(v):
        vals=design@v
        if np.min(vals)<=0:return 1e10+1e8*(-np.min(vals))
        frac=(vals-mu)/mu
        return 2*np.sum(mu*(frac-np.log1p(frac)))
    def der(v):
        vals=design@v
        if np.min(vals)<=0:
            return -1e8*design[np.argmin(vals)]
        return 2*((1-mu/vals)@design)
    bounds=[(.05*background,None),(-.75*background,.75*background)]+[(0,None)]*npos
    sol=minimize(dev,init,jac=der,bounds=bounds,method='L-BFGS-B',
                 options={'ftol':1e-13,'gtol':1e-8,'maxiter':500})
    assert sol.success,(sol.message,sol.x)
    return sol.fun

def signal_counts(B):
    return brentq(lambda s:fit(B*D+s*signal,B,CONT,0)-REF_Z**2,1,80)

def fisher_ratio(v,shift,EW,B):
    F=fg(shift,v)
    mu=B*(D+EW*F[:,0]+EW/3*F[:,1]+EW/5*np.sum(F[:,2:],axis=1))
    # Projection in sqrt of local Poisson information weight.
    def inf(X):
        t=signal/np.sqrt(mu)
        Q=X/np.sqrt(mu[:,None])
        return np.linalg.norm(t-Q@np.linalg.lstsq(Q,t,rcond=None)[0])**2
    return sqrt(inf(np.column_stack((CONT,F)))/inf(CONT))

def evaluate(v,shift,EW,B=DEF_B,grid=True,scale=1.):
    F=fg(shift,v)
    counts=scale*signal_counts(B)
    mu=B*(D+EW*F[:,0]+EW/3*F[:,1]+EW/5*np.sum(F[:,2:],axis=1))+counts*signal
    fix=sqrt(fit(mu,B,np.column_stack((CONT,F)),F.shape[1]))
    if not grid:return fix
    # Profile a group shift of +/-1 eV around the input atomic centroids,
    # with nominal velocity broadening held fixed. A grid + refinements
    # avoids presuming that the objective is globally unimodal.
    def loss(q):
        F=fg(q,v)
        return fit(mu,B,np.column_stack((CONT,F)),F.shape[1])
    qs=np.linspace(shift-1,shift+1,15)
    ys=[loss(z) for z in qs]
    opt=min(ys)
    for j in range(1,len(qs)-1):
        if ys[j]<=min(ys[j-1],ys[j+1]):
            opt=min(opt,minimize_scalar(loss,method='bounded',
                        bounds=(qs[j-1],qs[j+1])).fun)
    return fix,sqrt(opt)

# Independent continuous Gaussian overlap check.
S2=width(3510.5,150)
analytic=sqrt(2*SIG*S2/(SIG*SIG+S2*S2))*np.exp(-W*W/(2*(SIG*SIG+S2*S2)))
dense=np.linspace(-50,50,40001)
p=np.exp(-dense*dense/(2*SIG*SIG))
q=np.exp(-(dense-W)**2/(2*S2*S2))
assert abs((p@q)/sqrt((p@p)*(q@q))-analytic)<1e-9
print(f"templates: signal sigma={SIG:.4f} eV, foreground sigma(150 km/s)={S2:.4f} eV; one-line overlap {analytic:.4f}")
print(f"reference continuum {DEF_B:.2f} counts/eV/Ms; line {signal_counts(DEF_B):.2f} counts/Ms at continuum-only Asimov Z={REF_Z:.2f}")
print("velocity, input centroid shift, K-line EW, known-centroid profiled Z, +/-1 eV group profiled Z, Ms for 5 Asimov units, local Fisher Z ratio")
for v,sh,w in [(50,0,1),(150,0,0),(150,0,1),(150,0,3),(300,0,1),(300,0,3),(150,1,1),(300,1,3)]:
    Z,Y=evaluate(v,sh,w)
    print(f"{v:3d} {sh:+.0f} {w:.0f} {Z:.3f} {Y:.3f} {(5/Y)**2:.3f} {fisher_ratio(v,sh,w,DEF_B):.3f}")
for B in (1.3,2.2):
    Z,Y=evaluate(150,0,1,B)
    print(f"continuum alternate {B:.1f}: {Z:.3f}, {Y:.3f}")

for factor in (.64,.40):
    z,y=evaluate(150,0,1,scale=factor)
    print(f"signal column fraction {factor:.2f}: {z:.3f}, {y:.3f}, {(5/y)**2:.3f} Ms")

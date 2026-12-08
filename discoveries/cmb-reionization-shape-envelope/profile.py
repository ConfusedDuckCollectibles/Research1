"""Approximate Planck PR3/RELIKE Gaussian likelihood; arbitrary bounded x_e spline."""
import numpy as np
from pathlib import Path
from scipy.constants import G, c, parsec, physical_constants
from scipy.integrate import quad
from scipy.optimize import minimize,linprog

d=Path('RELIKE-master/relike/data/pl18_zmax30')
tab=np.loadtxt(d/'pc.dat')
z0=np.r_[6,tab[:,0],30]
S=np.vstack([np.zeros(5),tab[:,1:],np.zeros(5)])
mu=np.loadtxt(d/'mean.dat')
M=np.loadtxt(d/'invcov.dat')
V=np.linalg.inv(M)
u=np.loadtxt(d/'taumj.dat')
taufid=float(np.loadtxt(d/'taufid.dat'))
yHe=.2453368
base=1+yHe/(3.9715*(1-yHe))
helium=lambda z:(base-1)*(1+np.tanh((3.5-z)/.5))/2
H0=67.29736e3/(1e6*parsec)
om=.31482810
orad=9.3e-5
rho0=3*(100e3/(1e6*parsec))**2/(8*np.pi*G)
mp=physical_constants['proton mass'][0]
sigT=physical_constants['Thomson cross section'][0]
pref=c*sigT*rho0*.02224278*(1-yHe)/mp/H0
def kern(z):
    t=1+z
    return pref*t*t/np.sqrt((1-om-orad)+om*t**3+orad*t**4)
lo=quad(lambda z:kern(z)*(base+helium(z)),0,6,epsabs=1e-12)[0]
lo+=quad(lambda z:kern(z)*helium(z),6,30,epsabs=1e-12)[0]
fid=np.r_[base,np.full(len(z0)-2,.15),0.]
g=S@u/24
def ff(z):
    return np.interp(z,z0,g)
# Uniform physical depth minus PC inferred depth over 0 <= x_e <= base:
# linear functional extremum pointwise irrespective of smoothness.
qfid=lo+quad(lambda z:kern(z)*np.interp(z,z0,fid),6,30,points=z0[1:-1],limit=300,epsabs=2e-12)[0]
gf=quad(lambda z:ff(z)*np.interp(z,z0,fid),6,30,points=z0[1:-1],limit=300,epsabs=2e-12)[0]
delta0=lo-taufid+gf
p1=quad(lambda z:max(0,kern(z)-ff(z)),6,30,points=z0[1:-1],limit=500,epsabs=3e-10)[0]
p2=quad(lambda z:min(0,kern(z)-ff(z)),6,30,points=z0[1:-1],limit=500,epsabs=3e-10)[0]
print('Fid tau physically integrated, tabulated',qfid,taufid)
print('All bounded histories: physical tau minus PC tau in',delta0+base*p2,delta0+base*p1)
tmean=taufid+u@mu
sig=np.sqrt(u@V@u)
print('Mean and SD for compressed PC tau (no physical shape prior)',tmean,sig)

def run(h,target,monotone=False):
    z=np.linspace(6,30,round(24/h)+1)
    mid=(z[:-1]+z[1:])/2
    # Gauss–Legendre integration, exact for products of linear PC and x_e
    # when profile intervals refine the native PC knots.
    n=len(z)
    x,w=np.polynomial.legendre.leggauss(6)
    zq=mid[:,None]+x[None,:]*h/2
    block=w[None,:]*(h/2)
    f=(x+1)/2
    S_t=np.stack([np.interp(zq,z0,S[:,j]) for j in range(5)],axis=2)
    plef=(S_t*(block*(1-f))[:,:,None]).sum(axis=1)
    prig=(S_t*(block*f)[:,:,None]).sum(axis=1)
    B=(np.vstack([plef,np.zeros((1,5))])+np.vstack([np.zeros((1,5)),prig])).T/24
    tB=np.vstack([np.r_[((kern(zq)*block*(1-f)).sum(axis=1)),0],
                  np.r_[0,((kern(zq)*block*f).sum(axis=1))]]).sum(axis=0)
    ffid=np.interp(z,z0,fid)
    p0=B@ffid+mu
    def fval(y):
        s=B@y-p0
        return s@M@s
    def jac(y):
        return (2*(B@y-p0)@M)@B
    bounds=[(base,base)]+[(0,base)]*(n-2)+[(0,0)]
    eq=30*tB[None,:]
    rhs=np.array([30*(target-lo)])
    A=None if not monotone else np.diff(np.eye(n),axis=0)
    kw={} if A is None else dict(A_ub=A,b_ub=np.zeros(n-1))
    x0=linprog(np.zeros(n),A_eq=eq,b_eq=rhs,bounds=bounds,method='highs',**kw).x
    if x0 is None:return
    cs=[dict(type='eq',fun=lambda y:eq@y-rhs,jac=lambda y:eq)]
    if A is not None: cs.append(dict(type='ineq',fun=lambda y:-A@y,jac=lambda y:-A))
    sol=minimize(fval,x0,jac=jac,bounds=bounds,constraints=cs,method='SLSQP',options=dict(ftol=2e-10,maxiter=400))
    y=sol.x
    assert np.max(np.abs(eq@y-rhs))<2e-8,sol.message
    grad=jac(y)
    # Convexity: f(x) >= f(y)+grad dot (x-y) for every x.
    lp=linprog(grad,A_eq=eq,b_eq=rhs,bounds=bounds,method='highs',**kw)
    assert lp.success
    lb=fval(y)+lp.fun-grad@y
    print('step, target, monotone, chi2 lower, upper, tauPC',h,target,monotone,lb,fval(y),taufid+u@(B@(y-ffid)),flush=True)
    assert -.03 < lb-fval(y)<1e-7,(lb,fval(y),sol.message)
    if not monotone:
        np.savetxt(f'candidate-{h:g}-{target:g}.txt',np.c_[z,y],header='profile candidate under the Gaussian compression; not an astrophysical source model')

if __name__=='__main__':
    for h in [.25,.125]:
        for v in [.062,.075,.087,.090,.096]:
            run(h,v)
    for v in [.062,.090,.096]:run(.25,v,True)

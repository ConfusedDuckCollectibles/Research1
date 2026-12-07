"""Independent parameterization integrates directly in scale factor."""
from scipy.integrate import solve_ivp
from scipy.optimize import brentq,least_squares
from scipy.linalg import solve_triangular
import numpy as np
data=np.genfromtxt('mean.txt',dtype=None,encoding=None)
z,obs,obj=[data[name] for name in data.dtype.names]
C=np.loadtxt('cov.txt')
L=np.linalg.cholesky(C)
cl=299792.458
def out(theta,which,exponent):
 m,n,alpha=theta
 def E(a):return (m/a**3+(1-m)*a**n)**.5
 norm=1 if which=='I' else (n+6)*(1-m)/4
 def K(a):return -norm*a**(n+2)
 def rhs(a,q):
  r,k=q
  return [-np.sqrt(1-K(a)*r*r)/(a*a*E(a)), -k*r*r*(n+2)*K(a)/(2*a*(1-K(a)*r*r))]
 s=solve_ivp(rhs,(1,.18),(0.,1.),method='DOP853',dense_output=True,rtol=6e-12,atol=4e-14)
 a=np.array([brentq(lambda a:s.sol(a)[1]/a-1-zz,.18,1,xtol=1e-13) for zz in z])
 r,k=s.sol(a); fr,dk=rhs(a,(r,k)); zp=dk/a-k/a**2
 drdz=abs(fr/zp)
 radial=drdz/(1-K(a)*r*r)**((1-exponent)/2)
 transverse=r
 model=np.select([obj=='DM_over_rs',obj=='DH_over_rs'],[transverse,radial],default=(z*transverse*transverse*radial)**(1/3))
 return solve_triangular(L,cl/alpha*model-obs,lower=True)
target={('I',1):[.56391053,-.83562633,9463.07575,5.94592946],('I',0):[.40867969,-.58685744,10059.45377,52.53209332],('II',1):[.47019347,-.73941946,9592.49902,6.31625925],('II',0):[.39562029,-.64853197,9915.65823,36.65309097]}
for (w,b),vals in target.items():
 opt=least_squares(lambda x:out(x,w,b),[.43,-.7,9600],x_scale='jac',gtol=1e-10,ftol=1e-13,xtol=1e-13,bounds=([.01,-3,4000],[.99,3,20000]))
 chi=opt.fun@opt.fun
 ref=np.array(vals)
 print("diff",w,b,opt.x/ref[:3]-1,chi-ref[-1],flush=True)
 assert abs(chi-ref[-1])<1e-6 and np.max(abs(opt.x/ref[:3]-1))<1e-4
 print(w,b,opt.x,chi,flush=True)

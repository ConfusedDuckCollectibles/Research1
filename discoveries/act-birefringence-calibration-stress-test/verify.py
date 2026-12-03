from fit import *
from scipy.optimize import brentq
from scipy.linalg import solve_triangular
np.set_printoptions(precision=8)
def pwfit(sel,des,common,chol):
 X0=solve_triangular(chol,des[sel],lower=True,check_finite=False)
 Y0=solve_triangular(chol,y[sel],lower=True,check_finite=False)
 if common is not None:
  prior=np.linalg.cholesky(np.diag(optics**2)+common**2)
  Z=solve_triangular(prior,np.eye(5),lower=True)
  Xa=np.vstack([X0,np.column_stack([Z,np.zeros((5,X0.shape[1]-5))])])
  Ya=np.r_[Y0,np.zeros(5)]
 else:
  Xa=X0;Ya=Y0
 P=np.linalg.lstsq(Xa,Ya,rcond=1e-11)[0]
 R=Ya-Xa@P
 return (R[:len(Y0)]@R[:len(Y0)],R@R,P)

for top in [3000,3500]:
 mask=bin_edges[:,1]<=top
 L=np.linalg.cholesky(covar(mask,np.zeros(5)))
 hold=(L,True)
 d=np.column_stack([X,tpl(0)])
 for c in [0,.05,.08,.1,.15,.2,None]:
  ref=pwfit(mask,d,c,L)
  model_fit_R=model_fit(mask,d,scommon=c or 0.,sopt=optics if c is not None else None,hold=hold)
  assert np.max(abs(ref[2]-model_fit_R[0]))<1e-8
  delta=[]
  for j in [1,2,3,4]:
   dx=np.column_stack([X,tpl(j)])
   nv=pwfit(mask,dx,c,L)
   nv1=model_fit(mask,dx,scommon=c or 0.,sopt=optics if c is not None else None,hold=hold)
   assert np.max(abs(nv[2]-nv1[0]))<1e-8
   delta.append([nv[0]-ref[0],nv[1]-ref[1]])
  print(top, int(sum(mask)), c, 'mass order -28.00, -27.82, -27.43, -27.33; data, penalized deltas', np.round(delta,4))
for n in [0.08,0.1,0.12,None]:
 r=model_fit(dataidx,np.column_stack([X,const]),scommon=n or 0.,sopt=optics if n is not None else None,exact=True)
 r0=model_fit(dataidx,X,scommon=n or 0.,sopt=optics if n is not None else None,exact=True)
 print("full exact",n,r[0][-1],np.sqrt(r[1][-1,-1]),r0[2]-r[2],r0[2]+r0[3]-r[2]-r[3])
L=np.linalg.cholesky(covar(dataidx,np.zeros(5)));hold=(L,True)
def g(c):
 p,V,*_=model_fit(dataidx,np.column_stack([X,const]),scommon=c,hold=hold)
 return p[-1]/np.sqrt(V[-1,-1])
print('Full observed spectrum nuisance: two sigma at',brentq(lambda x:g(x)-2,0,.2))

"""An exact-rational certificate from the released central matrix (binary64 data)."""
import sys
from pathlib import Path
from hashlib import sha256
import sympy as S
from scipy.io import loadmat
path=Path(sys.argv[1] if len(sys.argv)>1 else 'Figure4a_rho_avg.mat')
assert sha256(path.read_bytes()).hexdigest()=='63169c565eb43830c261c6ea7744cfe788f4dddf012183e51e2dcd700be8c617'
x=loadmat(path)['rho']
r=S.Matrix([[S.Rational(float(v.real))+S.I*S.Rational(float(v.imag)) for v in row] for row in x])
r=(r+r.H)/2; r/=S.trace(r)
assert all(r[:i,:i].det()>0 for i in range(1,5))
P=[S.eye(2),S.Matrix([[0,1],[1,0]]),S.Matrix([[0,-S.I],[S.I,0]]),S.diag(1,-1)]
R=S.Matrix(4,4,lambda i,j:S.expand(S.trace(r*S.kronecker_product(P[i],P[j]))))
assert all(v.is_Rational for v in R)
G=S.diag(1,-1,-1,-1)
A=R*G*R.T
# By Lorentz-congruence normal form, A-zG is positive definite exactly
# when the timelike squared value is >z and all spacelike values are <z.
A0=A-S.Rational(9,20)*G
assert all(A0[:i,:i].det()>0 for i in range(1,5))
z=S.Symbol('z'); poly=(A*G).charpoly(z).as_poly()
assert poly.degree()==4
roots=[]
for ll,rr in [('0.0241905679','0.0241905681'),('0.0981327064','0.0981327066'),('0.3390843610','0.3390843612'),('0.5893485815','0.5893485818')]:
    lo,hi=S.Rational(ll),S.Rational(rr)
    assert poly.eval(lo)*poly.eval(hi)<0 and poly.count_roots(lo,hi)==1
    roots.append((lo,hi))
assert roots[-1][0]>S.Rational(9,20)>roots[-2][1]
low=sum(a for a,b in roots[:-1])/roots[-1][1]
high=sum(b for a,b in roots[:-1])/roots[-1][0]
assert S.Rational('0.782911250')<low<high<S.Rational('0.782911253')<1
print('Exact norm squared bounds:', float(low), float(high))
PPT=S.Matrix(4,4,lambda i,j:r[2*(i//2)+j%2,2*(j//2)+i%2])
assert PPT.det()<0   # positive semidefiniteness fails; electron-photon state is entangled

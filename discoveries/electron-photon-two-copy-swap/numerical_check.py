import numpy as np
from scipy.io import loadmat
np.set_printoptions(precision=12,suppress=True)
I=np.eye(2)
P=np.array([I,[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
r=loadmat('Figure4a_rho_avg.mat')['rho']
r=(r+r.conj().T)/2; r/=r.trace().real
pt=lambda q:q.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
def moment(q):
 return np.array([[np.trace(q@np.kron(u,v)).real for v in P] for u in P])
def invrt(q):
 eig,U=np.linalg.eigh(q);return (U/np.sqrt(eig))@U.conj().T
def whiten(q):
 q=q.copy()
 for i in range(1000):
  for side in (0,1):
   loc=np.trace(q.reshape(2,2,2,2),axis1=1-side,axis2=3-side)
   F=np.kron(invrt(loc),I) if side==0 else np.kron(I,invrt(loc))
   q=F@q@F.conj().T;q/=q.trace().real
  R=moment(q)
  if max(abs(R[0,1:]).max(),abs(R[1:,0]).max())<1e-13:break
 else:raise ValueError('normal form did not converge')
 return np.linalg.svd(R[1:,1:],compute_uv=False),q,i+1
def lorentz(q):
 R=moment(q); G=np.diag([1,-1,-1,-1])
 eig,U=np.linalg.eig(R@G@R.T@G)
 assert max(abs(eig.imag))<1e-12
 # R' = L_A R L_B^T normalized; the timelike left direction is that with
 # positive Minkowski norm. Minkowski sign unchanged by L_A.
 z=np.diag(U.conj().T@G@U).real
 pos=np.flatnonzero(z>0); assert len(pos)==1
 j=pos[0]; assert eig[j].real>0
 other=np.delete(eig.real,j); assert min(other)>-1e-12
 return np.sort(np.sqrt(np.maximum(other,0)/eig[j].real))[::-1]
vecs=np.array([[1,0,0,1],[1,0,0,-1],[0,1,1,0],[0,1,-1,0]])/np.sqrt(2)
def swap(q,a,v):
 t=np.einsum('bd,abcdefgh,fh->aceg',v.conj(),np.kron(q,a).reshape((2,)*8),v,optimize=True).reshape(4,4)
 p=t.trace().real
 return p,np.linalg.eigvalsh(pt(t/p))
print('source min',np.linalg.eigvalsh(r),'input PPT',np.linalg.eigvalsh(pt(r)))
print('target bell',vecs[0]@r@vecs[0])
for name,coherence in [('measured',1.)]:
 q=r.copy();q[:2,2:]/=coherence;q[2:,:2]/=coherence
 sv,norm,it=whiten(q); l=lorentz(q); assert np.max(abs(sv-l))<1e-10
 print(name,'minPSD',min(np.linalg.eigvalsh(q)), 'filtered singular values',sv,'sum squares',sv@sv,'iterations',it)
 for v in vecs:
  p,e=swap(q,q,v.reshape(2,2));print('swap',p,e)
 print('Bell-optimal aligned PPT lambda_min in normal form',(1-sv@sv)/4)

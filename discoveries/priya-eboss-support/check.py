from pathlib import Path
import sys
import numpy as np
from scipy.linalg import cholesky, eigvalsh, solve_triangular

pin='b98b655558998c3d4f12ea2a1fe79003709353ff'
repo=Path(sys.argv[1] if len(sys.argv)>1 and Path(sys.argv[1]).is_dir() else '.').resolve()
inp=repo/'lyaemu/data/boss_dr14_data'
d=np.loadtxt(inp/'Pk1D_data.dat')
c=np.loadtxt(inp/'Pk1D_cor.dat')
syst=np.loadtxt(inp/'Pk1D_syst.dat')
err=np.hypot(d[:,3],np.linalg.norm(syst,axis=1))
responses={}
for f in (repo/'dde_analysis/templates/union3').glob('*.csv'):
    z=float(f.stem.split('_z')[1].replace('p','.'))
    A=np.loadtxt(f,delimiter=',')
    A=A[np.argsort(A[:,0])]
    responses[z]=A
assert len(responses)==12
z_native=sorted(responses)
kmin=max(a[0,0] for a in responses.values()); kmax=min(a[-1,0] for a in responses.values())
grid=np.linspace(np.log10(kmin),np.log10(kmax),100)
snap=np.array([np.interp(10**grid,*responses[z].T) for z in z_native])
def ratio(k,z):
    rz=np.array([np.interp(z,z_native,col) for col in snap.T])
    return np.interp(np.log10(k),grid,rz,right=0)

def quad(C,y):
    t=solve_triangular(cholesky(C,lower=True),y,lower=True)
    q=float(t@t)
    assert np.isclose(q,y@np.linalg.solve(C,y),rtol=2e-13,atol=2e-13)
    return q

print('Template support', kmin, kmax)
print(' z    edge%      max_precision_ratio   raw     boosted  boost_zero  marginal')
total=np.zeros(4)
for z in np.unique(d[:,0]):
    if not 2.6<=z<=4: continue
    ii=np.flatnonzero(d[:,0]==z)
    k=d[ii,1]
    lo=k<.003-1e-12; hi=~lo
    assert len(ii)==35 and lo.sum()==4 and np.all(lo[:4])
    C=c[ii]*np.outer(err[ii],err[ii])
    e=ratio(k,z)
    assert np.ptp(e[lo])==0 and e[0]!=0
    vec=d[ii,2]*e
    B=C[np.ix_(lo,hi)]; A=C[np.ix_(lo,lo)]; D=C[np.ix_(hi,hi)]
    # Conditional retained precision, checked with an independent eigensystem.
    S=D-B.T@np.linalg.solve(A,B)
    scale=np.where(lo,np.sqrt(1000.),1.)
    boost=C*np.outer(scale,scale)
    P=np.linalg.inv(boost)[np.ix_(hi,hi)]
    assert np.allclose(P,np.linalg.inv(S),rtol=2e-12,atol=2e-12)
    L=cholesky(A,lower=True); H=cholesky(D,lower=True)
    W=solve_triangular(H,solve_triangular(L,B,lower=True).T,lower=True)
    rho=np.linalg.svd(W,compute_uv=False)[0]
    r=eigvalsh(P,np.linalg.inv(D))[-1]
    assert np.isclose(r,1/(1-rho*rho),rtol=2e-12)
    v=np.array([quad(C,vec),quad(boost,vec),quad(boost,vec*hi),quad(D,vec[hi])])
    print(f'{z:3.1f} {e[0]*100:+9.4f} {r:15.6f}', *(f'{x:10.6f}' for x in np.sqrt(v)))
    total+=v
print('Total S/N:',*(f'{x:.8f}' for x in np.sqrt(total)))

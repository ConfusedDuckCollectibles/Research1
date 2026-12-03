from pathlib import Path
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np,pandas as pd
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
from scipy.special import roots_legendre
from itertools import product,combinations
from math import factorial


from scipy.linalg.lapack import dpotrf,dpotri
d=pd.read_csv('d.csv')
m=pd.read_csv('dm.csv',sep=r'\s+',dtype={'CID':str},keep_default_na=False,usecols=['IDSURVEY','zHD','zHEL','MU','CID','FIELD'])
sz=len(d)
flat=np.load('dp.npz')['cov']
CCd=np.empty((sz,sz),dtype=float,order='F')
pos=0
for k in range(sz):
 CCd[k,k:]=flat[pos:pos+sz-k];pos+=sz-k
CCd,ie=dpotrf(CCd,lower=0,overwrite_a=1,clean=0);assert ie==0
CCd,ie=dpotri(CCd,lower=0,overwrite_c=1);assert ie==0
for k in range(sz):
 CCd[k+1:,k]=CCd[k,k+1:]
def prec(i,j):
 a=np.minimum.outer(i,j);b=np.maximum.outer(i,j)
 ix=a*sz-a*(a-1)//2+b-a
 return flat[ix].astype(float)
ba=pd.read_csv('bao-mean.txt',sep=r'\s+',comment='#',header=None)
cb=np.loadtxt('bao-cov.txt')
B=cho_factor(cb); bv=ba[1].to_numpy(); bzs=ba[0].to_numpy(); btype=ba[2].str[:2].to_numpy()
assert len(bv)==13 and set(btype)=={'DM','DH','DV'}
G,W=roots_legendre(32); G=(G+1)/2; W=W/2

def distances(p,z,zx):
    om,w0,wa=p
    def E(z):
        lp=np.log1p(z)
        return np.sqrt(om*np.exp(3*lp)+(1-om)*np.exp(3*(1+w0+wa)*lp-3*wa*z/(1+z)))
    SN=z*(1+zx)*np.sum(W/E(np.multiply.outer(z,G)),axis=-1)
    DM=bzs*np.sum(W/E(np.multiply.outer(bzs,G)),axis=-1); DH=1/E(bzs)
    ba=np.where(btype=='DM',DM,np.where(btype=='DH',DH,np.cbrt(bzs*DM**2*DH)))
    return 5*np.log10(SN),ba


from scipy.optimize import least_squares
from scipy.linalg import solve_triangular
def makefit(z,zh,C,S):
    X=S[:,None] if S.ndim==1 else S
    L=np.linalg.cholesky(C); R=np.linalg.cholesky(baoCov)
    def fit(y,ev):
     def resid(v):
      p=v[:3] if ev else [v[0],-1,0]
      n=v[3:] if ev else v[1:]
      sn,bo=distances(p,z,zh)
      return np.r_[solve_triangular(L,y-sn-X@n[1:],lower=True,check_finite=False),solve_triangular(R,bv-n[0]*bo,lower=True,check_finite=False)]
     init=([.31,-1,0] if ev else [.31])+[30,43]+([0] if X.shape[1]==2 else [])
     l=([.16,-2.5,-5] if ev else [.16])+[0,-100]+([-2] if X.shape[1]==2 else [])
     u=([.52,.2,3] if ev else [.52])+[100,100]+([2] if X.shape[1]==2 else [])
     ans=least_squares(resid,init,bounds=(l,u),ftol=2e-11,gtol=1e-9,xtol=2e-11)
     assert ans.success,ans
     v=ans.x
     p=v[:3] if ev else [v[0],-1,0]
     n=v[3:] if ev else v[1:]
     sn=ans.fun[:-len(bv)];bs=ans.fun[-len(bv):]
     return p,n[1:],n[0],sn@sn,bs@bs
    return fit
def diff(z,zh,C,X,y):
    f=makefit(z,zh,C,X)
    a,b=f(y,False),f(y,True)
    return (sum(a[-2:])-sum(b[-2:]),a,b)

s=d.merge(m[['IDSURVEY','zHD','zHEL','MU','CID','FIELD']],on=['IDSURVEY','zHD','zHEL','MU'],validate='one_to_one').sort_values('Index')
z=s.zHD.to_numpy();h=s.zHEL.to_numpy();y=s.MU.to_numpy(); C=CCd

D=np.stack([np.ones(len(s)),s.IDSURVEY.to_numpy()!=10],axis=1)
part=s.FIELD.str[0].to_numpy()
sums=np.zeros(3)
baoCov=cb.copy()
for field in 'CESX':
    ii=np.where(part==field)[0]; jj=np.where(part!=field)[0]
    assert np.all(D[ii,1]==0)
    const=makefit(z[jj],h[jj],C[np.ix_(jj,jj)],D[jj])
    evolving=makefit(z[jj],h[jj],C[np.ix_(jj,jj)],D[jj,0])
    cross=prec(ii,jj); ppt=prec(ii,ii); K=cho_factor(ppt)
    out=[]
    for fit,co,k in [(const,False,2),(evolving,True,1),(const,True,2)]:
     p,offs,scale,sn,ba=fit(y[jj],co)
     f,bb=distances(p,z,h)
     r=y-f-D[:,:k]@offs
     rc=r[ii]+cho_solve(K,cross@r[jj])
     ch=rc@(ppt@rc)
     f0=np.arange(sz); full=0
     for k0 in range(0,sz,64):
      sel=f0[k0:k0+64]; full+=r[sel]@(prec(sel,f0)@r)
     assert abs(ch-(full-sn))<2e-6,(ch,full,sn)
     out.append(ch)
     print(field, k, co, f'test {ch:.8f}',f'train {sn+ba:.6f}', p,offs,flush=True)
    print('field result',field,len(ii), *[round(v,6) for v in out],'baseline-minus-evolving=',round(out[0]-out[1],6),flush=True)
    sums+=out
print('total',sums,'baseline minus evolving',sums[0]-sums[1],flush=True)
assert np.allclose(sums,[1427.93571697,1429.37958705,1433.42236923],rtol=0,atol=0.002)

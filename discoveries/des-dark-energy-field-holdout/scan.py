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

d=pd.read_csv('d.csv')
o=pd.read_csv('o.csv',dtype={'CID':str}).reset_index().rename(columns={'index':'io'})
m=pd.read_csv('dm.csv',sep=r'\s+',dtype={'CID':str},keep_default_na=False)
j=d.merge(m[['IDSURVEY','zHD','zHEL','MU','CID','FIELD']],on=['IDSURVEY','zHD','zHEL','MU'],validate='one_to_one').merge(o,on=['CID','IDSURVEY'],suffixes=('_d','_o'),validate='one_to_one').sort_values('Index')
assert len(j)==1718 and np.array_equal(j.zHD_d,j.zHD_o) and np.array_equal(j.zHEL_d,j.zHEL_o)
iD=j.Index.to_numpy();iO=j.io.to_numpy()
assert np.array_equal(d.Index,np.arange(len(d)))
P=np.zeros((len(d),len(d)));P[np.triu_indices(len(d))]=np.load('dp.npz')['cov']; P+=np.triu(P,1).T
CCd=cho_solve(cho_factor(P),np.eye(len(d)))
a=np.loadtxt('ocov.txt')
assert a[0]==len(o)
CCo=a[1:].reshape(len(o),len(o))+np.diag(o.MUERR_FINAL**2)
for C in [CCo,CCd]:
 assert np.max(np.abs(C-C.T))<1e-7
 print('Diag quartiles',np.quantile(np.diag(C),[0,.25,.5,.75,1]))
print('d uses MUERR?',max(abs(np.diag(CCd)-d.MUERR**2)),np.median(np.diag(CCd)-d.MUERR**2))
Cs=[CCo[np.ix_(iO,iO)],CCd[np.ix_(iD,iD)]]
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

def makefit(z,zh,C,S):
    X=S if S.ndim==2 else S[:,None]
    L=cho_factor(C); Px=cho_solve(L,X)
    D=X.T@Px
    cf=cho_factor(D)
    def fit(y,apply_cpl,ret=False):
      def f(p,vec=False):
        ps=p if apply_cpl else [p[0],-1,0]
        mod,ba=distances(ps,z,zh)
        if not np.isfinite(mod).all() or not np.isfinite(ba).all(): return 1e15
        Y=y-mod
        sol=cho_solve(cf,Y@Px)
        r=Y-X@sol
        sn=r@cho_solve(L,r)
        bb=cho_solve(B,ba)
        s=(bb@bv)/(bb@ba)
        rb=bv-s*ba
        b=rb@cho_solve(B,rb)
        if vec: return np.array(ps),sol,s,sn,b
        return sn+b
      bounds=[(.16,.52),(-2.5,.2),(-5.,3.)] if apply_cpl else [(.16,.52)]
      starts=[[.31,-.8,-.6],[.31,-1,0],[.36,-.5,-1.5]] if apply_cpl else [[.31]]
      res=min((minimize(f,v,bounds=bounds,method='L-BFGS-B',options={'ftol':5e-13,'gtol':1e-5,'maxiter':200}) for v in starts),key=lambda t:t.fun)
      assert np.all(np.isfinite(res.x)), res
      return f(res.x,True)
    return fit

def diff(z,zh,C,X,y):
    f=makefit(z,zh,C,X)
    a,b=f(y,False),f(y,True)
    return (sum(a[-2:])-sum(b[-2:]),a,b)
z=j.zHD_d.to_numpy();zh=j.zHEL_d.to_numpy();s=j.IDSURVEY.to_numpy(); old=j.MU_o.to_numpy(); new=j.MU_d.to_numpy()
low=s!=10
ys=np.column_stack([old,new]);out={}
for co in [0,1]:
 fit=makefit(z,zh,Cs[co],np.ones(len(j)))
 for lo,hi in product(range(2),repeat=2):
    y=np.where(low,ys[:,lo],ys[:,hi])
    a,b=fit(y,False),fit(y,True)
    out[(lo,hi,co)]=sum(a[-2:])-sum(b[-2:])
    print('factor',lo,hi,co,round(out[(lo,hi,co)],8),'LCDM',a[0],a[-2:],'CPL',b[0],b[-2:],flush=True)
allsh=[]
for m0 in range(3):
  ot=list(set(range(3))-{m0});v=0
  for t in range(3):
   for inds in combinations(ot,t):
    a=tuple(int(i in inds) for i in range(3));b=tuple(int(i in inds or i==m0) for i in range(3))
    v+=(out[b]-out[a])*factorial(t)*factorial(2-t)/6
  allsh.append(v)
print('shapley',allsh,'from',out[(0,0,0)],'to',out[(1,1,1)],flush=True)

for co,y in [(0,old),(1,new)]:
 X=np.column_stack([np.ones(len(j)),low]);d,a,b=diff(z,zh,Cs[co],X,y)
 print('step',co,d,a[1],b[1])
target=np.array([12.19193009,11.59219093,10.12476359,9.52055191,16.44012141,9.78926609,13.34651791,7.37332034])
assert np.allclose(list(out.values()),target,rtol=0,atol=3e-5)
assert np.allclose(allsh,[-2.3552445,-3.40015674,.93679150],rtol=0,atol=3e-5)

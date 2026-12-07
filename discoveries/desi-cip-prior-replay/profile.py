"""Profile the publicly released DESI CIP likelihood without a B_CIP prior."""
from pathlib import Path
import argparse
import json
import sys
import numpy as np
from scipy.optimize import least_squares
root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('--package',type=Path,default=root/'cip')
parser.add_argument('--witnesses',type=Path)
parser.add_argument('--fast',action='store_true')
args=parser.parse_args()
sys.path.insert(0,str(args.package/'scripts'))
from likelihood import Likelihood,ICIP,IBN,IBL
from model import model_fog
L=Likelihood(cip_positive=True)
M=np.linalg.cholesky(L.cinv).T
y=M@L.y
bounds=np.arange(len(L.lo))!=ICIP
rng=np.random.default_rng(261207674)
V=np.zeros((len(L.y),2))
for j in range(2):
    n=len(L.s0)+len(L.s2)
    V[j*n:j*n+len(L.s0),j]=np.interp(L.s0,L.tpl.s,L.xi_cip)
MV=M@V
chains=args.package/'data'/'chains'
ch=np.load(chains/'chain_mp_lumw1c_cippos_q140_fog.npz')
idx=np.argsort(-ch['weights'])[:8]
lo0,hi0=L.lo[bounds],L.hi[bounds]
seed0=ch['samples'][idx][:,bounds]
assert np.all(L.active==np.arange(12))
def chi(B,previous=None):
    # For B >= 1 optimise sqrt(B) times each response; this keeps
    # the numerical coordinates regular as B tends to infinity.
    sc=1 if B<1 else np.sqrt(B)
    lo,hi=lo0.copy(),hi0.copy()
    if np.isfinite(B):
        lo[[IBN,IBL]]*=sc
        hi[[IBN,IBL]]*=sc
    else:
        lo[[IBN,IBL]],hi[[IBN,IBL]]=-25,25
    def fun(x):
        t=np.insert(x,ICIP,0.)
        if np.isfinite(B):
            t[[IBN,IBL]]/=sc
            amps=(B/sc**2)*x[[IBN,IBL]]**2
        else:
            t[[IBN,IBL]]=0
            amps=x[[IBN,IBL]]**2
        return M@model_fog(t,L.tpl,L.s0,L.s2,L.xi_cip) + MV@amps-y
    nxt=[*(seed0[:3]), (lo0+hi0)/2]
    if previous is not None:nxt.append(previous)
    for n in (-1,1):
        for l in (-1,1):
            z=seed0[0].copy()
            z[[IBN,IBL]]=np.array([n,l])*.07
            nxt.append(z)
    sols=[]
    for x in nxt:
        x=np.clip(x,lo+1e-12,hi-1e-12)
        opt=least_squares(fun,x,bounds=(lo,hi),xtol=2e-10,ftol=2e-10,gtol=2e-10,
                          x_scale='jac',max_nfev=500)
        sols.append((opt.fun@opt.fun,opt.x,opt.optimality,opt.success))
    val,x,k,ok=min(sols,key=lambda a:a[0])
    d=x[[IBN,IBL]]
    p=d*d*(B/sc**2 if np.isfinite(B) else 1)
    print(f'{B:.8g},{val:.10f},{d[0]:.9f},{d[1]:.9f},{p[0]:.9f},{p[1]:.9f},{sum(v[3] for v in sols)}/{len(sols)}',flush=True)
    if args.witnesses:
        with args.witnesses.open('a') as out:
            json.dump({'B_CIP':float(B) if np.isfinite(B) else 'infinity',
                       'chi2':float(val),'scaling':float(sc) if np.isfinite(B) else 'infinity',
                       'parameters_without_B_CIP':x.tolist()},out)
            out.write('\n')
    return x
if __name__=='__main__':
    print('B_CIP,chi2,bN_scaled,bL_scaled,productN,productL,converged',flush=True)
    x=None
    grid = (0,0.00003,0.0001,0.0003,0.001,0.003,0.01,0.03,0.1,0.3,1.,10.,1e3,1e5,np.inf)
    if args.fast: grid=(0,.003,.008,.01,.012,.015,.02,.3,1e5,np.inf)
    for B in grid:
        x=chi(B,x)

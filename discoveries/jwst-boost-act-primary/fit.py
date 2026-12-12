"""ACT DR6 foreground-marginalized polarization projection and covariance audit."""
import sys
import numpy as np
import sacc
from scipy.linalg import cholesky,solve_triangular
from scipy.optimize import lsq_linear
from pathlib import Path

src=Path(sys.argv[1]) if len(sys.argv)>1 else Path('predictions.npz')
z=np.load(src)
DATA=Path(sys.argv[2]) if len(sys.argv)>2 else Path('v1.0/dr6_data_cmbonly.fits')
a=sacc.Sacc.load_fits(str(DATA))
types={'cl_00':0,'cl_ee':1,'cl_0e':3}
out={}
def run(pols,lmin,lmax=6500):
    ix,ell,labels,wvec=[],[],[],[]
    for p in pols:
        for r,t in a.get_tracer_combinations(p):
            ls,y,ids=a.get_ell_cl(p,r,t,return_ind=True)
            m=(ls>=lmin)&(ls<=lmax)
            ids=ids[m];w=a.get_bandpower_windows(ids)
            ix.extend(ids);ell.extend(ls[m])
            labels.extend([p]*len(ids));wvec.append((p,r,t,ids,w.values,w.weight.T))
    ix=np.asarray(ix);labels=np.asarray(labels);ell=np.asarray(ell)
    data=a.mean[ix]
    C=a.covariance.covmat[np.ix_(ix,ix)]
    assert (np.linalg.eigvalsh(C)>0).all()
    def binper(pred):
        ret=np.concatenate([W @ pred[L,types[p]] for p,r,t,ii,L,W in wvec])
        # Independent matrix orientation and CMB spectrum units check:
        twin=np.asarray([np.dot(w,pred[L,types[p]]) for p,r,t,ii,L,W in wvec for w in W])
        assert np.allclose(ret,twin,rtol=1e-11,atol=1e-11)
        return ret
    pred0=binper(z["base"])
    d={}
    for cov_mode,cv in [('full',C),('diag',np.diag(np.diag(C)))]:
        K=cholesky(cv,lower=True)
        def wh(Y):return solve_triangular(K,Y,lower=True)
        yw=wh(data)
        def evaluate(P):
            yw0=wh(P)
            raw=(yw-yw0)@(yw-yw0)
            # Free independent per-mode amplitudes; for TE+EE these equal free A_act,P_act.
            D=wh(np.stack([np.where(labels==p,P,0.) for p in pols],axis=1))
            fit=np.linalg.lstsq(D,yw,rcond=None)[0]
            assert (fit>0).all()
            prof=np.linalg.norm(yw-D@fit)**2
            return raw,prof,fit
        null,pnull,fnull=evaluate(pred0)
        D0=wh(np.stack([np.where(labels==p,pred0,0.) for p in pols],axis=1))
        print(pols,lmin,lmax,cov_mode,'n',len(ix),'min/max',min(ell),max(ell),'null raw/profile',null,pnull,'scales',fnull)
        for k in sorted(z.files):
            if '_b' not in k or not any(k.endswith(v) for v in ['b0.18','b0.34','b1.15']):continue
            v=binper(z[k]); raw,prof,fit=evaluate(v)
            t=wh(v-pred0)
            s0=np.linalg.norm(t)
            s1=np.linalg.norm(t-D0 @ np.linalg.lstsq(D0,t,rcond=None)[0])
            direct=(data-v)@np.linalg.solve(cv,data-v)
            assert abs(direct-raw)<1e-8
            print(k,'dchi2',raw-null,prof-pnull,'distance',s0,s1)
            d[cov_mode+'|'+k]=[raw-null,prof-pnull,s0,s1]
    return d

for group in [['cl_0e','cl_ee'],['cl_00','cl_0e','cl_ee'],['cl_ee']]:
    for start in [600,2175]:
        out['+'.join(group)+f'|{start}']=run(group,start)
import json
with open('out_'+src.stem+'.json','w') as f:json.dump(out,f,indent=2)


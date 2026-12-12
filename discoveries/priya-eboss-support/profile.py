import legacy as l
import numpy as np
import scipy.optimize as so
import scipy.linalg as la
import sys
from scipy.optimize._numdiff import approx_derivative
c=l.c
lo=np.array([-.4,.75,.8,1.2e-9,3.5,2.6,1.3,.65,.14,6.5,.03,-1,-.3,-.03])
hi=np.array([.25,1.25,1.05,2.6e-9,4.1,3.2,3.,.75,.146,8,.07,1.,.3,.03])
print('uses GPy snapshot, not published chain',flush=True)
strength=float(sys.argv[1]) if len(sys.argv)>1 else 2.0
cases=[('boost_clamp',4.),('boost_observed',4.),('boost_zero',4.),
       ('cut_clamp',4.),('cut_zero',4.),('raw_clamp',4.),('raw_observed',4.),
       ('raw_zero',4.),('boost_clamp',3.8),('boost_clamp',3.6),('cut_clamp',3.6)]
for mode,zmax in cases:
    if len(sys.argv)>2 and f"{mode}:{zmax:.1f}" not in sys.argv[2:]:
        continue
    rows=[]
    for z in l.models:
        if z>zmax:continue
        ii=np.flatnonzero(c.d[:,0]==z); k=c.d[ii,1]; ok=k>=.003
        C=c.c[ii]*np.outer(c.err[ii],c.err[ii])
        if mode.startswith('boost'):
            mlt=np.where(ok,1,np.sqrt(1000)); C=C*np.outer(mlt,mlt)
        if mode.startswith('cut'):
            C=C[np.ix_(ok,ok)]
        rows.append((z,k,c.d[ii,2],la.cholesky(C,lower=True),ok))
    def resid(v,eps=None):
        q=lo+v[:14]*(hi-lo)
        if eps is None:eps=v[-1]
        out=[]
        for z,k,y,L,ok in rows:
            m,s,t=l.pred(q,z,k)
            r=m+eps*(t if mode.endswith('zero') else s*ok if mode.endswith('observed') else s)-y
            if mode.startswith('cut'):r=r[ok]
            out.append(la.solve_triangular(L,r,lower=True,check_finite=False))
        return np.concatenate([*out,(strength**.5)*np.array([(q[7]-.70)/.015,(q[10]-.05)/.005])])
    opt={}
    seed=np.clip((l.dde-lo)/(hi-lo),1e-6,1-1e-6)
    seed2=np.clip((l.lcd-lo)/(hi-lo),1e-6,1-1e-6)
    for eps in [None,0,.71,1.]:
        runs=[]
        for seed0 in [seed,seed2]:
            if eps is None:
                seed0=np.r_[seed0,.07]; bounds=(np.zeros(15),np.r_[np.ones(14),2])
            else:bounds=(0,1)
            r=so.least_squares(resid,seed0,args=(eps,),bounds=bounds,max_nfev=145,ftol=1e-11,gtol=1e-7,jac=lambda v,fixed:approx_derivative(lambda w:resid(w,fixed),v,method='3-point',abs_step=1e-5,bounds=bounds))
            runs.append((2*r.cost,r))
        best,r=min(runs,key=lambda pair:pair[0]);opt[eps]=best;seed=r.x[:14]
        print(mode,zmax,eps,'%.7f'%best,'epsbest',r.x[-1] if eps is None else '', 'starts', [round(s[0],6) for s in runs], 'evals', r.nfev, 'optimality',r.optimality,flush=True)
    print('DELTA',mode,zmax,[round(float(opt[e]-min(opt[None],opt[0],opt[.71],opt[1.])),6) for e in [0,.71,1.]],flush=True)

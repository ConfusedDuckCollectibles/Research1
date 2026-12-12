"""Independent Schur likelihood decomposition and additive TT-shape sensitivity."""
import sys
import numpy as np
from scipy.linalg import cho_factor,cho_solve
import sacc
from scipy.interpolate import interp1d
from pathlib import Path
d=sacc.Sacc.load_fits("v1.0/dr6_data_cmbonly.fits")
ttshape=Path(sys.argv[2]) if len(sys.argv)>2 else Path('deps/fgspectra/data/cl_ksz_bat.dat')
kt=np.loadtxt(ttshape)
kfun=interp1d(kt[:,0],kt[:,1]/np.interp(3000,kt[:,0],kt[:,1]),bounds_error=False,fill_value=(0,kt[-1,1]/np.interp(3000,kt[:,0],kt[:,1])))
z=np.load(sys.argv[1] if len(sys.argv)>1 else "predictions_hi.npz")
cuts=[]
for dtype,typ in [("cl_00",0),("cl_0e",3),("cl_ee",1)]:
    for t,u in d.get_tracer_combinations(dtype):
        ell,y,ix=d.get_ell_cl(dtype,t,u,return_ind=True)
        j=ix[(ell>=2175)&(ell<=6500)]
        w=d.get_bandpower_windows(j)
        cuts.append((typ,j,w.values,w.weight.T))
I=np.concatenate([x[1] for x in cuts])
P=len(cuts[0][1])
C=d.covariance.covmat[np.ix_(I,I)]
C_P=C[P:,P:]
cond=C[:P,P:]@np.linalg.inv(C_P)
C_T=C[:P,:P]-cond@C[P:,:P]
y=d.mean[I]
S=np.zeros(len(I))
S[:P]=cuts[0][3]@kfun(cuts[0][2])
const=np.zeros(len(I));const[:P]=1
part1=np.r_[np.zeros(P),np.ones(len(cuts[1][1])),np.zeros(len(cuts[-1][1]))]
part2=1-part1;part2[:P]=0
bd=[1-part1-part2,part1,part2]
def shell(s):
    return np.concatenate([w@s[l,k] for k,i,l,w in cuts])
def q(res,c):
    return res@cho_solve(cho_factor(c),res)
def fit(m,extra=()):
    design=np.column_stack([m*v for v in bd]+list(extra))
    c=cho_factor(C)
    left=cho_solve(c,design)
    theta=np.linalg.solve(design.T@left,design.T@cho_solve(c,y))
    return q(y-design@theta,C),theta
if __name__ == "__main__":
    m0=shell(z["base"])
    base=y-m0
    groups=[(),(S,),(const,),(S,const)]
    basefit=[fit(m0,g) for g in groups]
    for name in ["all_k30_b1.15","z6to15k01_k30_b1.15","all_k30_b0.18","z6to15k01_k30_b0.18"]:
        m=shell(z[name]);r=y-m
        total=q(r,C)-q(base,C)
        pol=q(r[P:],C_P)-q(base[P:],C_P)
        cond_delta=q(r[:P]-cond@r[P:],C_T)-q(base[:P]-cond@base[P:],C_T)
        assert np.isclose(pol+cond_delta,total)
        print(name,'fixed total, polarization, conditional TT',total,pol,cond_delta)
        for k,j in enumerate(groups):
            qq,par=fit(m,j)
            print(' nuisance',k,'contrast',qq-basefit[k][0],'base scales/shapes',basefit[k][1],'variant scales/shapes',par)
    

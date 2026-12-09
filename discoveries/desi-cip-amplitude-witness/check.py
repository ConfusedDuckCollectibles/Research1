"""Replay the explicit DESI DR1 large-CIP likelihood witness two ways."""
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import RegularGridInterpolator

R=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(R/'scripts'))
from likelihood import Likelihood, calibration_factor
from model import model_fog

reference=3500.
conversion=2*np.pi**2*2.1e-9
witness=np.array([2.074862363334974,2.1707776089868327,-.11457317830727831,
    .14803504681581536,conversion*reference**2,-.0014982183674978721,
    -.0025786595689702837,9.461262245540644e-05,.00036316100030530686,
    .010901721651556477,2.172624420303478,6.0000001137081656])
best=np.array([2.074394910580778,2.174063927099385,-.8249043613696241,
    1.0538228232282556,.009612374197049486,-.0015,-.0025127703871257612,
    9.43733165910661e-05,.00041402362861325814,0.,2.347116701384516,
    5.999999906416997])

L=Likelihood(cip_positive=True)
x=np.load(R/'data/lrg_multipoles.npz')
sep=x['s']; i0=(sep>40)&(sep<200); i2=(sep>40)&(sep<140)
def stack(f):
    return np.concatenate([f[...,0,i0],f[...,1,i2]],axis=-1)
y=np.r_[stack(x['xi_num']),stack(x['xi_lumw1c'])]
jk=np.column_stack([stack(x['jk_num']),stack(x['jk_lumw1c'])]).astype(float)
N,K=jk.shape
precision=((N-K-2)/(N-1))*np.linalg.inv(((N-1)**2/N)*np.cov(jk,rowvar=False))
t=np.load(R/'data/templates/templates_fog.npz')
grid=[t['kstars'],t['sigv']]
f=float(t['growth_f'])
def independent(theta):
    bn,bl,dn,dl,c,on,ol,qn,ql,m,k,v=theta
    s=t['s']
    tab={key:RegularGridInterpolator(grid,t[key])((k,v))
         for key in ('A0_0','A0_1','A0_2','B0_0','B0_1','A2_0','A2_1','A2_2','B2_0','B2_1')}
    x1=np.array([np.interp(k,grid[0],j) for j in t['xi1'].T])
    def xi(l,b,d):
        return sum(j*tab[f'A{l}_{u}'] for u,j in enumerate([b*b,2*b*f,f*f])), \
            2*d*(b*tab[f'B{l}_0']+f*tab[f'B{l}_1'])
    blocks=[]
    for b,d,o,q in ((bn,dn,on,qn),(bl,dl,ol,ql)):
        a,p=xi(0,b,d); z,h=xi(2,b,d)
        blocks.extend([np.interp(sep[i0],s,a+p+o+m*x1*np.gradient(a,s))
                       + c*d*d*np.interp(sep[i0],s,t['xi_cip']),
                       np.interp(sep[i2],s,z+h+q)])
    return np.concatenate(blocks)
def upstream(theta):
    return model_fog(theta,L.tpl,L.s0,L.s2,L.xi_cip)
def polynomial(model,observed,weight,theta):
    zs=theta.copy();zs[2:5]=0.
    lin=theta.copy();lin[4]=0.
    per_unit=model(lin)-model(zs)
    residual=observed-model(theta)+per_unit
    return np.array([residual@weight@residual,-2*residual@weight@per_unit,
                     per_unit@weight@per_unit])
u=polynomial(upstream,L.y,L.cinv,witness)
v=polynomial(independent,y,precision,witness)
np.testing.assert_allclose(u,v,atol=2.e-3,rtol=0)
np.testing.assert_allclose(u,[100.98770674157502,-1.0748275845722182,
    .08370428862406575],atol=2.e-3,rtol=0)
r=L.y-upstream(best)
baseline=r@L.cinv@r
ri=y-independent(best)
np.testing.assert_allclose(baseline,ri@precision@ri,rtol=0,atol=2.e-3)
assert abs(baseline-97.2178036414)<2.e-3
print('polynomial (ascending powers)',u)
print('independent polynomial',v)
print('unrestricted witness chi2',baseline)
print('calibration multiplier',calibration_factor())
cap=max(np.polynomial.polynomial.polyval(f,u) for f in (0,7.))
print('upper chi2 on the path, all A >=500:',cap,
      'raw delta vs best found:',cap-baseline,
      'calibrated delta:',(cap-baseline)/calibration_factor()**2)
for A in (500.,1000.,2000.,2690.,3500.,1.e4,1.e6):
    frac=reference/A
    z=witness.copy();z[2:4]*=frac;z[4]/=frac**2
    assert np.allclose(z[2:4]**2*z[4],witness[2:4]**2*witness[4])
    r=L.y-upstream(z); ri=y-independent(z)
    value=np.polynomial.polynomial.polyval(frac,u)
    np.testing.assert_allclose([r@L.cinv@r,ri@precision@ri],[value,value],rtol=0,atol=2.e-3)
    print(f'A={A:10.0f}, chi2={value:.7f}')

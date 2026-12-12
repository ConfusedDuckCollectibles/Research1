"""Generate CAMB spectra for the stated matter-bias template in several redshift windows."""
import os
import sys
import camb
import numpy as np
from scipy.integrate import trapezoid
from scipy.constants import c
from scipy.interpolate import PchipInterpolator
from pathlib import Path

acc=int(sys.argv[1]) if len(sys.argv)>1 else 1
nchi=int(sys.argv[2]) if len(sys.argv)>2 else 1700
output=Path(sys.argv[3]) if len(sys.argv)>3 else Path('predictions.npz')
lmax=10000
p=camb.CAMBparams()
p.set_cosmology(H0=67.36,ombh2=.02237,omch2=.1200,mnu=.06,tau=.0544,omk=0)
p.InitPower.set_params(As=2.1005e-9,ns=.9649)
p.set_for_lmax(lmax,lens_potential_accuracy=acc,lens_output_margin=2250)
p.min_l_logl_sampling=6000
p.DoLateRadTruncation=False
p.set_matter_power(redshifts=np.geomspace(1,1090,85)[::-1]-1,kmax=60.)
p.WantTransfer=True
p.NonLinear=camb.model.NonLinear_both
p.NonLinearModel.set_params(halofit_version='mead2020')
r=camb.get_results(p)
L=r.Params.max_l
print('CAMB ready',camb.__version__,L,flush=True)
base=r.get_lens_potential_cls(lmax=L)[:,0]
native=r.get_lensed_scalar_cls(lmax=lmax,CMB_unit='muK')
primary_native=r.get_unlensed_scalar_cls(lmax=lmax,CMB_unit='muK')
def relens(phi):
    return r.get_lensed_cls_with_spectrum(np.maximum(phi,0.),lmax=lmax,CMB_unit='muK')
zero=relens(base)
print('Relensing null/native absolute max',np.max(np.abs(zero-native),axis=0),flush=True)
# CAMB Weyl is k^2 times the dimensionless Weyl potential.
pk=r.get_matter_power_interpolator(nonlinear=True,var1='Weyl',var2='Weyl',hubble_units=False,k_hunit=False)
cs=r.conformal_time(0)-r.tau_maxvis
gates=[(0.,1089.,0.),(6.,1089.,0.),(6.,15.,0.),(6.,15.,.1),(9.,15.,.1)]
types=['all','z6up','z6to15','z6to15k01','z9to15k01']
ch=np.linspace(.1,cs,nchi)
z=r.redshift_at_comoving_radial_distance(ch)
ells=np.unique(np.rint(np.r_[np.geomspace(2,110,100),np.arange(110,L+60,36),[L]]).astype(int))
ells=ells[(ells>=2)&(ells<=L)]
allk=(ells[:,None]+.5)/ch[None,:]
geom=((cs-ch)/(ch**2*cs))**2
fac=(ells*(ells+1.))**2/(np.pi/2) # projected convergence times 2/pi is CAMB clpp convention
def pieces(ch,z,kills):
    k=(ells[:,None]+.5)/ch[None,:]
    ok=(k>=pk.kmin)&(k<pk.kmax)
    v=np.zeros(k.shape)
    v[ok]=pk.P(np.broadcast_to(z,k.shape)[ok],k[ok],grid=False)
    win=((cs-ch)/(ch**2*cs))**2
    partial=v*win[None,:]/k**4
    return k,partial
results={'ell':np.arange(lmax+1),'native':native,'unlensed':primary_native,'base':zero,'input_clpp':base,'ells':ells}
for kcut in [5.,10.,30.,50.]:
 for (za,zb,ka),t in zip(gates,types):
    if kcut not in (10.,30.) and t not in ('all','z6to15k01'): continue
    xa=r.comoving_radial_distance(za) if za else .1
    xb=min(cs,r.comoving_radial_distance(zb))
    # Split the integration interval at gate boundaries, not interpolation across a step.
    cc=np.linspace(xa,xb,nchi if za==0 else nchi//2)
    zz=r.redshift_at_comoving_radial_distance(cc)
    kk,W=pieces(cc,zz,kcut)
    s=trapezoid(W*np.where((kk>=ka)&(kk<=kcut),(zz[None,:]/100)*(kk/.1)**2,0),cc,axis=1)*fac
    ans=np.zeros(L+1)
    ans[2:]=PchipInterpolator(ells,s)(np.arange(2,L+1))
    n=f'{t}_k{kcut:g}'
    results[n+'_clppdiff']=ans
    print(n,'relative lens response at L=700,2000,6000',[1.15*ans[i]/base[i] for i in [700,2000,6000]],flush=True)
    for b in (.18,.34,1.15):
     results[f'{n}_b{b:g}']=relens(base+b*ans)
np.savez(output,**results)


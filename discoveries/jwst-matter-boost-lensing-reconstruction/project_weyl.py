import camb,numpy as np,sys
from scipy.integrate import trapezoid
from camb import model
Lmax=3100
p=camb.CAMBparams()
p.set_cosmology(H0=67.36,ombh2=.02237,omch2=.1200,mnu=.06,tau=.0544)
p.InitPower.set_params(As=2.100e-9,ns=.9649)
p.set_for_lmax(Lmax,lens_potential_accuracy=2)
p.NonLinearModel.set_params(halofit_version="mead2016")
p.set_matter_power(redshifts=np.expm1(np.linspace(0,np.log1p(1090),50))[::-1],kmax=75)
p.NonLinear=model.NonLinear_both
res=camb.get_results(p)
maxchi=res.comoving_radial_distance(1089)
l=np.arange(2,Lmax+1)
lens=res.get_lens_potential_cls(lmax=Lmax)
from scipy.integrate import simpson
wp=res.get_matter_power_interpolator(nonlinear=True,var1="Weyl",var2="Weyl",hubble_units=False,k_hunit=False,extrap_kmax=110)
print("Limber boundary L+0.5",.1*res.comoving_radial_distance(6),flush=True)
r=np.zeros((11,Lmax+1))
u=np.linspace(0,1,3001)
for start in range(0,len(l),64):
    L=l[start:start+64,None]
    def go(z0,z1,klo=0,khi=100,mod=True):
        lo=np.maximum(res.comoving_radial_distance(z0),(L+.5)/khi)
        hi=np.minimum(res.comoving_radial_distance(z1),(L+.5)/klo) if klo else np.full_like(lo,res.comoving_radial_distance(z1))
        ch=lo+np.maximum(hi-lo,0)*u
        zz=res.redshift_at_comoving_radial_distance(ch.ravel()).reshape(ch.shape)
        k=(L+.5)/ch
        w=((maxchi-ch)/(ch**2*maxchi))**2/k**4*(L*(L+1))**2
        rat=1.15*zz/100*(k/.1)**2 if mod else 1.
        return simpson(w*wp.P(zz,k,grid=False)*rat,x=u,axis=1)*np.maximum(hi-lo,0)[:,0]
    den=go(0,1089,mod=False)
    for i,args in {2:(0,1089,0,10),3:(0,1089,0,30),4:(0,1089),5:(6,1089),6:(6,20),7:(6,20,.1),9:(0,6),10:(20,1089)}.items(): r[i,L[:,0]]=go(*args)/den
    r[0,L[:,0]]=den
np.savez("theoryweyl.npz",r=r,clkk=np.pi/2*lens[:,0])

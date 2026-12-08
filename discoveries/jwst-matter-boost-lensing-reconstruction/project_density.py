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
pki=res.get_matter_power_interpolator(nonlinear=True,hubble_units=False,k_hunit=False,extrap_kmax=110)
pklinear=res.get_matter_power_interpolator(nonlinear=False,hubble_units=False,k_hunit=False,extrap_kmax=110)
maxchi=res.comoving_radial_distance(1089)
f0=1.5*p.omegam*(p.H0/299792.458)**2
l=np.arange(2,Lmax+1)
lens=res.get_lens_potential_cls(lmax=Lmax)
for N in (4200,):
    z=np.unique(np.r_[np.geomspace(.00001,1090,N),6,10,20,50,100,1089]); z=z[z<=1089]
    h=res.hubble_parameter(z); chi=res.comoving_radial_distance(z)
    r=np.stack([np.zeros(Lmax+1) for _ in range(11)])
    for lo in range(0,l.size,100):
        L=l[lo:lo+100]; k=(L[:,None]+.5)/chi
        kk=np.clip(k,1e-5,100)
        zz=np.broadcast_to(z,kk.shape)
        nl=pki.P(zz,kk,grid=False); lin=pklinear.P(zz,kk,grid=False)
        w=f0**2*(1+z)**2*(1-chi/maxchi)**2*(299792.458/h)
        intg=lambda x:trapezoid(x,z,axis=1)
        base=intg(nl*w*(k<=100))
        fs=1.15*z/100*(k/.1)**2
        models=[base, intg(nl*w*(z>=6)*(k<=100))/base, intg(nl*w*fs*(k<=10))/base, intg(nl*w*fs*(k<=30))/base,intg(nl*w*fs*(k<=100))/base,intg(nl*w*fs*(z>=6)*(k<=100))/base,intg(nl*w*fs*(z>=6)*(z<=20)*(k<=100))/base,intg(nl*w*fs*(z>=6)*(z<=20)*(k>=.1)*(k<=100))/base,intg(lin*w*fs*(k<=100))/intg(lin*w*(k<=100)),intg(nl*w*fs*(z<6)*(k<=100))/base,intg(nl*w*fs*(z>=20)*(k<=100))/base]
        for i,x in enumerate(models):r[i,L]=x
    print("N",N,"CAMB ratio / channels at 50 200 500 750 1000 1250 2000 3000",flush=True)
    ii=np.array([50,200,500,750,1000,1250,2000,3000]);print(r[0,ii]/(np.pi/2*lens[ii,0]),flush=True)
    print(r[1:,ii],flush=True)
    np.savez(f"theoryhi{N}.npz",r=r,clkk=np.pi/2*lens[:,0])

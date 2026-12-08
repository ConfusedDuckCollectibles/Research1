"""Check explicit positive monotone projected profiles against Figure 5b."""
from math import pi,sqrt,log,exp
from scipy.integrate import quad
from scipy.special import i0e
from scipy.stats import ncx2
M=5.05e5
K=1.24845e14
D=3600*pi/(180*3600)
FWHM=sqrt(8*log(2))
# Entries: telescope, angular bounds in arcsec, plotted low/high (1e18/cm^2).
BANDS=[
 ('FAST',0,60,3.08743,3.95496),
 ('FAST',60,120,2.08660,2.95413),
 ('FAST',120,180,.96736,1.64303),
 ('FAST',180,240,.09909,.67014),
 ('FAST',240,300,0.,.31933),
 ('VLA',0,26.3,13.68901,20.71337),
 ('VLA',26.3,52.6,8.07004,13.20083),
]
# Disk radius in kpc and relative mass. Normalize rounded coordinates.
PROFILES={
 'compact':[(.2179,.106573472),(.78535,.225169159),
             (1.39968333,.146307443),(1.94935,.554669762)],
 'extended':[(.54446667,.390169606),(.54608333,.092751618),
              (3.26855,.007336849),(3.27016667,.542461764)],
}
def kernel(R,a,b,s,alt=False):
    if not alt:
        def integrand(u):
            nc=R*R*u/(s*s)
            return ncx2.cdf((b/s)**2,2,nc)-ncx2.cdf((a/s)**2,2,nc)
    else:
        def integrand(u):
            rho=R*sqrt(u)
            def density(r):
                return r/(s*s)*exp(-.5*((r-rho)/s)**2)*i0e(r*rho/(s*s))
            return quad(density,a,b,epsabs=1e-11,epsrel=1e-10)[0]
    return quad(integrand,0,1,epsabs=1e-11,epsrel=1e-10)[0]
for name,p in PROFILES.items():
    norm=sum(w for _,w in p)
    for t,a,b,l,h in BANDS:
        s=(174. if t=='FAST' else 52.65)*D/FWHM
        a,b=a*D,b*D
        values=[sum(w*kernel(R,a,b,s,alt) for R,w in p)/norm*M*K/(pi*(b*b-a*a))/1e18 for alt in (False,True)]
        assert abs(values[0]-values[1])<1e-7
        assert l<values[0]<h,(name,t,a,b,l,h,values)
        print(name,t,round(b,6),round(values[0],5),l,h)
    for cut in [.5,2.]:
        print(name,'fraction inside',cut,sum(w*min(1.,(cut/R)**2) for R,w in p)/norm)
    s=52.65*D/FWHM
    peak=sum(w*2*s*s/(R*R)*(1-exp(-.5*(R/s)**2)) for R,w in p)/norm*M*K/(2*pi*s*s)/1e18
    print(name,'VLA peak column in 1e18/cm2',peak)
    assert 16.74-1.e-6<=peak<=24.86

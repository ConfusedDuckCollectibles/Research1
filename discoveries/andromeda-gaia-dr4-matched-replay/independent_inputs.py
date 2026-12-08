"""Observational inputs and coordinate transformation for the four-galaxy experiment."""
import numpy as np
import astropy.units as u
from astropy.coordinates import Galactocentric, SkyCoord, galactocentric_frame_defaults
from scipy.stats import truncnorm
from colossus.cosmology import cosmology
from colossus.utils import constants

# Wu et al. (arXiv:2603.22863), Table 1; masses in 10^10 solar masses.
WU2026={
 "MW":{"m":(100.,20.),"c":(10.,2.)},
 "M31":{"dmod":(24.407,.032),"pmra":(45.9,8.1),"pmdec":(-20.5,6.6),"vr":(-301.,1.),"m":(130.,40.),"c":(15.,2.5)},
 "LMC":{"dmod":(18.477,.026),"pmra":(1910.,20.),"pmdec":(229.,47.),"vr":(262.2,3.4),"m":(15.,5.),"c":(10.,2.)},
 "M33":{"dmod":(24.67,.07),"pmra":(30.6,5.7),"pmdec":(19.,5.7),"vr":(-179.2,1.8),"m":(30.,10.),"c":(10.,2.)},
}
GALAXY_ORDER=("MW","M31","LMC","M33")
coords={"M31":(10.68470833,41.26875),"LMC":(80.89416667,-69.75611111),"M33":(23.46206906,30.66017511)}
cosmo=cosmology.setCosmology("planck18",persistence="")
def g_nfw(c):
    return np.log1p(c) - c/(1+c)
def to_galactocentric(g,mu,a,d,rv):
    ra,dec=coords[g]
    sky=SkyCoord(ra=ra*u.deg,dec=dec*u.deg,distance=(10**(mu/5-2))*u.kpc,
          pm_ra_cosdec=a*u.uas/u.yr,pm_dec=d*u.uas/u.yr,radial_velocity=rv*u.km/u.s,frame="icrs")
    with galactocentric_frame_defaults.set("v4.0"):
        x=sky.transform_to(Galactocentric())
    return x.cartesian.xyz.to_value(u.kpc).T,x.velocity.d_xyz.to_value(u.km/u.s).T

def build_initial_conditions(params,galaxies,n):
    keys=[(g,k) for g in galaxies for k in WU2026[g]]
    p=np.zeros((n,4,3));v=p.copy();data={}
    for seed,(g,k) in enumerate(keys):
        a,b=params[g][k]
        data[g,k]=truncnorm(-2,2,loc=a,scale=b).rvs(size=n,random_state=np.random.RandomState(seed))
    for i,g in enumerate(galaxies[1:],1):
        p[:,i],v[:,i]=to_galactocentric(g,*(data[g,k] for k in ("dmod","pmra","pmdec","vr")))
    return {"positions":p,"velocities":v,"observables":data,
            "masses":np.column_stack([data[g,"m"] for g in galaxies]),
            "concentrations":np.column_stack([data[g,"c"] for g in galaxies])}

def nfw_halo_properties(m,c):
    h=cosmo.h
    r200=(m*(1e10*h)/((4*np.pi/3)*200*cosmo.rho_c(0)))**(1/3)/h
    rs=r200/c
    x=2.162581587064612
    v=np.sqrt(constants.G*m*1e10*g_nfw(x)/(x*rs*g_nfw(c)))
    return rs,r200,v

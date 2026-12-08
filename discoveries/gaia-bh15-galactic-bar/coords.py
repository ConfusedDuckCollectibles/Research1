"""Retrieve the Gaia BH15 binary-system row and sample Galactic phase space."""
import ast as literal
import csv
import hashlib
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen, Request
import numpy as np
import astropy.units as u
import astropy.coordinates as c
K = (1*u.km/u.s).to_value(u.kpc/u.Myr)
TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
QUERY = "SELECT TOP 1 * FROM gaiadr4.bh_two_body_orbit WHERE source_id=4144158418573343744"
PIN = "b8a99f1e01ab7746658b1a1e22d4ef8b1ecf99fd5faff63f1b555613e540a3ac"

def fetch():
    p = Path("tap1.csv")
    if not p.exists():
        params = {"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","QUERY":QUERY}
        req=Request(TAP+"?"+urlencode(params),headers={"User-Agent":"Research1 orbit replay"})
        with urlopen(req,timeout=60) as r:
            p.write_bytes(r.read())
    if hashlib.sha256(p.read_bytes()).hexdigest() != PIN:
        raise RuntimeError("ESA input bytes differ from the snapshot; inspect before reuse.")
def coords(n=257,correction=0.05132712727027691,seed=515):
    fetch()
    with open('tap1.csv') as inp: cat=next(csv.DictReader(inp))
    F=('ra','dec','parallax','pmra','pmdec','center_of_mass_velocity')
    m=np.array([float(cat[k]) for k in F])
    m[2]+=correction
    err=np.array([float(cat[k+'_error']) for k in F])
    err[:2]/=3.6e6
    err[0]/=np.cos(np.deg2rad(m[1]))
    full=np.eye(14); it=iter(literal.literal_eval(cat['correlations']))
    for j in range(14):
        for i in range(j):full[i,j]=full[j,i]=next(it)
    ind=[0,1,2,3,4,10]
    assert np.linalg.eigvalsh(full).min()>0
    cov=full[np.ix_(ind,ind)]*err[:,None]*err[None,:]
    X=np.concatenate((m[None,:],np.random.default_rng(seed).multivariate_normal(m,cov,n-1)))
    sc=c.SkyCoord(ra=X[:,0]*u.deg,dec=X[:,1]*u.deg,distance=u.kpc/X[:,2],
            pm_ra_cosdec=X[:,3]*u.mas/u.yr,pm_dec=X[:,4]*u.mas/u.yr,radial_velocity=X[:,5]*u.km/u.s)
    frame=c.Galactocentric(galcen_distance=8.275*u.kpc,z_sun=20.8*u.pc,
                         galcen_v_sun=c.CartesianDifferential([8.4,251.8,8.4]*u.km/u.s))
    gc=sc.transform_to(frame)
    return gc.cartesian.xyz.to_value(u.kpc),gc.velocity.d_xyz.to_value(u.kpc/u.Myr)

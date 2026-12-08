"""GWTC-2.1 public map diagnostic; not a replay of new strain fits."""
import sys
from math import pi,log
import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy_healpix import HEALPix, uniq_to_level_ipix
a=SkyCoord('14h30m41.67s','+35d57m03.8s')
for file in sys.argv[1:]:
    with fits.open(file) as h:
        t=h[1].data
        names=set(t.names)
        if 'UNIQ' in names:
            lev,ipix=uniq_to_level_ipix(t['UNIQ'])
            nside=2**lev
            area=pi/(3*nside.astype(float)**2)
            den=np.array(t['PROBDENSITY'])
            j=[i for i in np.unique(lev) if np.any((lev==i)&(ipix==HEALPix(nside=2**int(i),order='nested').lonlat_to_healpix(a.ra,a.dec)))]
            assert len(j)==1,(file,j)
            j=j[0]
            loc=int(np.flatnonzero((lev==j)&(ipix==HEALPix(nside=2**int(j),order='nested').lonlat_to_healpix(a.ra,a.dec)))[0])
        else:
            ns=int(h[1].header['NSIDE'])
            area=np.full(12*ns**2,pi/(3*ns**2))
            den=np.array(t['PROB']).ravel()/area
            loc=int(HEALPix(nside=ns,order=h[1].header['ORDERING'].lower()).lonlat_to_healpix(a.ra,a.dec))
        prob=den*area
        assert np.isclose(prob.sum(),1,atol=2e-5),prob.sum()
        order=np.argsort(-den)
        cum=np.cumsum(prob[order])
        k=np.searchsorted(cum,.90)+1
        A=area[order[:k]].sum()
        cred_rank=prob[den>den[loc]].sum()
        print(file)
        print('sky lnB at host, all-sky maximum lnB, credible rank, 90%-area deg^2',log(4*pi*den[loc]),log(4*pi*den.max()),cred_rank,A*(180/pi)**2)
        if cred_rank < .90:
            # Compare to a selected chance candidate uniform inside the 90% region.
            print('conditional 90% lnB at host, maximum conditional lnB, fraction of area as dense',log(A*den[loc]/.90),log(A*den.max()/.90),area[den>=den[loc]].sum()/A)
        if {'DISTMU','DISTSIGMA','DISTNORM'}<=names:
            print('distance-conditional parameters at host',*[np.asarray(t[c]).ravel()[loc] for c in ('DISTMU','DISTSIGMA','DISTNORM')])

import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u
from pathlib import Path
import json
fsc=SkyCoord(35.7408333333,-48.5124722222,unit='deg')
D={}
for p in sorted(Path('band4').glob('*offset.tbl')):
    v=np.loadtxt([x for x in p.read_text().splitlines() if x.strip() and x.strip()[0] in '-0123456789'])
    g=SkyCoord(v[:,2],v[:,3],unit='deg',frame='fk4',equinox='B1950').icrs
    g=SkyCoord(g.ra,g.dec)
    E,N=fsc.spherical_offsets_to(g)
    X=np.array([E.arcmin,N.arcmin]).T
    loc=(abs(v[:,0])<8.5)
    h=np.array([np.ones(loc.sum()),v[loc,0]]).T
    B=np.linalg.lstsq(h,X[loc],rcond=None)[0]
    f=B[1]/np.linalg.norm(B[1])
    c=np.array([f[1],-f[0]])
    err=np.max(np.linalg.norm(X[loc]-h@B,axis=1))
    q=(B.tolist(),f.tolist(),c.tolist(),float(B[0]@c),float(err),float(B[0]@f))
    D[p.name.replace('_offset.tbl','_srcfit.tbl')]=q
    print(p.name, 'origin',np.round(B[0],4),'along',np.round(B[1],4),'cross=',np.round(q[3],4),'maxerr arcmin=',np.round(err,5))
Path('geometry4.json').write_text(json.dumps(D,indent=1))

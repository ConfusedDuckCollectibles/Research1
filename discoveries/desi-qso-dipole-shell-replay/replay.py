"""Reproduce the fixed- and varying-shell dipole checks on DESI DR1 QSO."""
import numpy as np
from pathlib import Path
from hashlib import sha256
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.optimize import minimize

def xyz(ra,dec):
    ra=np.deg2rad(ra); dec=np.deg2rad(dec)
    return np.column_stack((np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)))

def lb(v):
    mag=np.linalg.norm(v)
    r=np.rad2deg(np.arctan2(v[1],v[0]))
    d=np.rad2deg(np.arcsin(v[2]/mag))
    c=SkyCoord(ra=r*u.deg,dec=d*u.deg).galactic
    return np.round([mag,c.l.deg,c.b.deg],5)

CATS = {
    'QSO_NGC_clustering.dat.fits':'9d01efdc6dc3c2a403369e5a8e0f7129a8ff08b5e503d9b0c6b91b7bc589f784',
    'QSO_SGC_clustering.dat.fits':'875c67fe9ef5c03c1daf9fe5606f254b3ab6e91c4fb01ef304f6fa9a7a2c1bc4'
}

def get():
    for f,h in CATS.items():
        assert sha256(Path(f).read_bytes()).hexdigest() == h, f
    tabs=[fits.getdata(f,1) for f in CATS]
    dat={k:np.concatenate([a[k] for a in tabs]).astype(float) for k in ['Z','RA','DEC','NTILE','WEIGHT','WEIGHT_SYS','WEIGHT_COMP','WEIGHT_ZFAIL']}
    sel=(dat['Z']>.8)&(dat['Z']<2.1)
    assert np.count_nonzero(sel) == 856831
    return {k:v[sel] for k,v in dat.items()}
def each(i,v,n):return np.bincount(i,weights=v,minlength=n)
def setup(z,vec,w,binning='width',n=390,off=0.):
    if binning=='quantile':edges=np.quantile(z,np.linspace(0,1,n+1))
    elif binning=='log':edges=np.expm1(np.linspace(np.log1p(.8),np.log1p(2.1),n+1))
    else:edges=np.linspace(.8,2.1,n+1)+off*(1.3/n)
    b=np.searchsorted(edges,z,side='right')-1
    U=(b>=0)&(b<n)
    b,z,vec,w=b[U],z[U],vec[U],w[U]
    m=each(b,w,n);w2=w*w/each(b,w*w,n)[b]
    r0=z-each(b,w*z,n)[b]/m[b]
    zn=vec*(1+z)[:,None]
    mvec=np.column_stack([each(b,w*zn[:,k],n)/m for k in range(3)])
    zbar=each(b,w*z,n)/m
    X=(1+zbar[b,None])*vec-mvec[b]
    B=np.linalg.solve(X.T@(w2[:,None]*X),-X.T@(w2*r0))
    return b,z,vec,w,w2,m,B
def compare(n=390):
    d=get(); z=d['Z']; vec=xyz(d['RA'],d['DEC'])
    tile=d['NTILE'].astype(int); wcomp=d['WEIGHT_COMP']
    avg=each(tile,wcomp,tile.max()+1)/np.maximum(each(tile,None,tile.max()+1),1)
    wprod=wcomp*d['WEIGHT_ZFAIL']*d['WEIGHT_SYS']/avg[tile]
    print('n',len(z),'weight ratio',np.quantile(d['WEIGHT']/wprod,[0,.25,.5,.75,1]))
    c=299792.458
    cref=SkyCoord(l=203.19*u.deg,b=17.03*u.deg,frame='galactic').icrs
    Bref=xyz([cref.ra.deg],[cref.dec.deg])[0]*357.95/c
    for name,w in [('public',d['WEIGHT']),('recomputed',wprod),('unit',np.ones_like(z))]:
      for btype in ('width','log','quantile'):
        b,zz,v,w1,w2,m,B=setup(z,vec,w,btype,n)
        def objective(beta):
            b2=beta@beta
            dob=(1+v@beta)/(1-b2)**.5
            zj=each(b,w1*((1+zz)*dob-1),n)/m
            resid=zz-zj[b]+(1+zj[b])*(v@beta)
            return (w2*resid**2).sum()
        opt=minimize(lambda v:objective(1e-3*v),1000*B,method='Nelder-Mead',options={'xatol':1e-8,'fatol':1e-15})
        assert np.linalg.norm(opt.x)*c*1e-3 < 2 and objective(Bref)/opt.fun>3.5
        print(name,btype,'linear',lb(c*B),'numeric',lb(c*opt.x*1e-3),'objectives ratio reported/zero/best',objective(Bref)/opt.fun,objective(np.zeros(3))/opt.fun)
    for nn in (1,4,10,40,100,200,390,500,780,1560):
        b,zz,v,w1,w2,m,B=setup(z,vec,d['WEIGHT'],'width',nn)
        print('width grid',nn,lb(c*B))
if __name__ == '__main__':
    compare()
    C=299792.458
    d=get(); z=d['Z']; V=xyz(d['RA'],d['DEC']); w=d['WEIGHT']; N=390
    def vec_gal(l,b):
        s=SkyCoord(l=l*u.deg,b=b*u.deg,frame='galactic').icrs
        return xyz([s.ra.deg],[s.dec.deg])[0]
    edge=np.linspace(.8,2.1,N+1)
    def same_b_fit(y,b,s):
        Q=V[s]; y=y[s]; b=b[s]; ww=w[s]
        m=each(b,ww,N); w2=ww*ww/each(b,ww*ww,N)[b]
        rr=y-each(b,ww*y,N)[b]/m[b]
        ybar=each(b,ww*y,N)/m
        a=np.column_stack([each(b,ww*(1+y)*Q[:,k],N)/m for k in range(3)])
        X=(1+ybar[b,None])*Q-a[b]
        return -np.linalg.solve(X.T@(X*w2[:,None]),X.T@(w2*rr))
    baseline=setup(z,V,w)[-1]
    for l,b in ((264.021,48.253),(203.19,17.03),(0,0),(132,-32)):
     for v0 in (370.,):
        beta=v0/C*vec_gal(l,b); y=(1+z)*np.sqrt(1-beta@beta)/(1+V@beta)-1
        i0=np.searchsorted(edge,z,side='right')-1
        iy=np.searchsorted(edge,y,side='right')-1
        ok=(iy>=0)&(iy<N)
        old=same_b_fit(y,i0,ok)-same_b_fit(z,i0,ok)
        new=same_b_fit(y,iy,ok)-same_b_fit(z,i0,ok)
        assert abs(C*np.linalg.norm(old)-v0) < 0.1 and C*np.linalg.norm(new)<3
        print('injection',l,b,v0,np.sum(ok),'fixed labels',lb(C*old),'rebin measured',lb(C*new),'projection',C*new@vec_gal(l,b))
    # Alternative shell-membership convention: trial de-Doppler shift before sorting.
    def dynamic(beta,kind='width'):
        di=(1+V@beta)/np.sqrt(1-beta@beta)
        r=(1+z)*di-1
        ed=edge if kind=='width' else np.quantile(r,np.linspace(0,1,N+1))
        ids=np.searchsorted(ed,r,side='right')-1
        ok=(ids>=0)&(ids<N); ii=ids[ok]; wt=w[ok]
        zb=each(ii,wt*r[ok],N)/each(ii,wt,N)
        er=z[ok]-zb[ii]+(1+zb[ii])*(V[ok]@beta)
        W=wt*wt/each(ii,wt*wt,N)[ii]
        return np.sum(W*er*er)
    for mode in ('width','quantile'):
        for l,b in ((203.19,17.03),(264.021,48.253)):
            for v in (0.,100.,200.,357.95,500.):
                print('dynamic',mode,l,b,v,dynamic(v/C*vec_gal(l,b),mode)/dynamic(np.zeros(3),mode))
    # Direct dependence on an externally chosen frame when those shell labels are then held fixed.
    for l,b in ((264.021,48.253),(203.19,17.03),(0,0),(132,-32)):
        beta=370/C*vec_gal(l,b)
        dd=(1+V@beta)/np.sqrt(1-beta@beta)
        back=(1+z)*dd-1
        indices=np.searchsorted(edge,back,side='right')-1
        ok=(indices>=0)&(indices<N)
        B=same_b_fit(z,indices,ok)
        print('held labels from seed',l,b,'recovered',lb(C*B), 'parallel',C*B@vec_gal(l,b))


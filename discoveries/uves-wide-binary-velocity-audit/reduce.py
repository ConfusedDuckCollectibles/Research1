"""Differential UVES radial velocities from original CCD frames and sky/solar templates."""
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.coordinates import EarthLocation, SkyCoord
from astropy import units as U
from astropy.time import Time
from astropy.utils import iers
from scipy.ndimage import gaussian_filter1d, percentile_filter
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
from scipy.signal import find_peaks
iers.conf.auto_download=False
C=299792.458
path=Path('inputs')
S=fits.getdata(path/'iag.fits',1)
v=S['v'].astype(float); flux=gaussian_filter1d(S['s'].astype(float),3)
sol=CubicSpline(v,np.log(np.clip(flux/gaussian_filter1d(flux,100),.10,1.08)))
wave,trans=np.load(path/'telluric_reference_atlas.npy')
l=wave.astype(float); t=(1000/l)**2
n=1+1e-8*(5792105/(238.0185-t)+167917/(57.362-t))
ww=(1e7/l/n)[::-1]
Atm=CubicSpline(ww,np.log(np.clip(gaussian_filter1d(trans[::-1].astype(float),4),.04,1.02)))
# Pin approximate CCD20 dispersion to rounded values; a separate fit solves offset,
# slope and curvature, and does not take previous trace products, masks or RVs.
pars={4:(15385.24,.0619854,3.95144e-6),7:(15876.10,.0641237,3.854999e-6)}
bands={4:(650.0,656.3),7:(627.2,632.4)}
Y=np.arange(4096)
def extract(d,order,w,shift_x):
    ys=np.arange(170,3940,42)
    def profile(y):
        p=np.percentile(d[y-15:y+16],67,axis=0)
        return gaussian_filter1d(p,2)
    p=profile(2000); pk,_=find_peaks(p,distance=46,prominence=120)
    # nominal y=2000 centers determined by ordering the detector traces
    nominal={4:702,7:1114}[order]+shift_x
    last=int(pk[np.argmin(abs(pk-nominal))])
    if abs(last-nominal)>32: raise ValueError(('order',order,last))
    centers={}
    for side in [ys[ys>=2000],ys[ys<2000][::-1]]:
        prev=last
        for y in side:
            p=profile(int(y)); a=max(prev-15,0); b=min(prev+16,len(p))
            loc=a+np.argmax(p[a:b])
            if abs(loc-prev)>12: break
            centers[y]=loc;prev=loc
    z=np.array(sorted(centers)); x=np.array([centers[i] for i in z])
    coef=np.polynomial.polynomial.polyfit((z-2000)/2000,x,4)
    for step in range(3):
        m=abs(x-np.polynomial.polynomial.polyval((z-2000)/2000,coef))<5
        if m.sum()<35: raise ValueError(('poor trace',order,m.sum()))
        coef=np.polynomial.polynomial.polyfit((z[m]-2000)/2000,x[m],4)
    xi=np.rint(np.polynomial.polynomial.polyval((Y-2000)/2000,coef)).astype(int)
    assert np.min(xi)>24 and np.max(xi)<d.shape[1]-25
    cut=d[Y[:,None],xi[:,None]+np.arange(-22,23)]
    bg=np.median(np.column_stack((cut[:,:4],cut[:,-4:])),axis=1)
    f=np.maximum(np.sum(cut[:,22-w:23+w]-bg[:,None],axis=1),1.)
    return np.log(np.clip(f/gaussian_filter1d(percentile_filter(f,71,size=111),22),.07,1.15))
def fit(z,k):
    y=Y-2000.; x=y/1550
    q=np.polynomial.polynomial.polyval(y,pars[k])
    lam=1e7/q
    use=(abs(x)<1)&(lam>bands[k][0])&(lam<bands[k][1])
    q,x,z=q[use],x[use],z[use]
    # Atmosphere-avoidance at initial approximate pixel map, for broad alignment only.
    tm=np.max(np.array([-Atm(q+a) for a in np.linspace(-1,1,61)]),axis=0)
    ks=(tm<.038)
    if ks.sum()<150: raise ValueError(('too few stellar pixels',k,ks.sum()))
    def corr(a): return -np.corrcoef(sol(q[ks]+a),z[ks])[0,1]
    coarse=np.arange(-5,5.01,.04); off=coarse[np.argmin([corr(a) for a in coarse])]
    def star(p):
        a,b,c,d0,d1,d2,h=p
        qq=q+a+b*x+c*x*x
        return h*sol(qq)+d0+d1*x+d2*x*x, qq
    st=least_squares(lambda p:(star(p)[0]-z)[ks],[off,0,0,0,0,0,1],
      bounds=([-8,-.5,-.5,-.3,-.2,-.2,.15],[8,.5,.5,.3,.2,.2,2.5]),
      loss='soft_l1',f_scale=.035,max_nfev=100).x
    m,qq=star(st)
    # Search all 160 km/s of relative template frame; no prior stellar or Gaia RV.
    ar=np.linspace(-4.2,4.2,521)
    zz=np.clip(z-m,-.7,.15); wt=np.clip(1+3*sol(qq),.03,1)
    def corra(a):
        a=Atm(qq+a)
        i=(a<-.016)|(tm>.02)
        return -np.corrcoef(a[i]*wt[i],zz[i]*wt[i])[0,1] if i.sum()>100 else 1.
    best=ar[np.argmin([corra(a) for a in ar])]
    def model(p):
        aa=p[:7]; shift,stretch,depth=p[7:]
        mm,qq=star(aa)
        return mm+depth*Atm(qq+shift+stretch*x)
    sub=least_squares(lambda pp:model(pp)-z,np.r_[st,best,0,1],
       bounds=([-8,-.5,-.5,-.3,-.2,-.2,.15,-5,-.3,.05],[8,.5,.5,.3,.2,.2,2.5,5,.3,4]),
       loss='soft_l1',f_scale=.032,max_nfev=125).x
    m,qq=star(sub[:7])
    tt=Atm(qq+sub[7]+sub[8]*x); line=tt<-.02
    # Positive applied wavenumber shift to the atmosphere means negative
    # stellar velocity in that frame (redshift corresponds to lower wavenumber).
    tv=-C*sub[7]/np.median(qq)
    return (tv,np.corrcoef(tt[line],(z-m)[line])[0,1],np.corrcoef(m[ks],z[ks])[0,1],len(q))
rows=[]
site=EarthLocation.from_geodetic(-70.404167,-24.627222,2635)
for group,paths in (('HD926xx',sorted((path/'a').glob('UVES.*.fits'))),('HD25927',sorted((path/'b').glob('UVES.*.fits')))):
  assert len(paths)==4, (group,paths)
  for i,p in enumerate(paths):
    with fits.open(p) as f:
        h=f[0].header; d=f[1].data.astype(np.float32)
        star=h['OBJECT']; t=Time(h['DATE-OBS'],scale='utc')+h['EXPTIME']*.5*U.s
        rvb=SkyCoord(h['RA']*U.deg,h['DEC']*U.deg).radial_velocity_correction(obstime=t,location=site).to_value(U.km/U.s)
        for k in pars:
            for w in (8,13):
                shift_x=36 if group=="HD25927" and i<3 else 0
                tv,ac,sc,npix=fit(extract(d,k,w,shift_x),k)
                print(group,i,p.stem,star,k,w,round(rvb,6),round(tv,6),round(tv+rvb,6),round(ac,4),round(sc,4),npix,flush=True)
                rows.append((group,i,p.stem,star,k,w,rvb,tv,tv+rvb,ac,sc,npix))
import csv
with open('frame-results.csv','w') as f:
    r=csv.writer(f);r.writerow(['group','frame','archive_id','object','order','half_ap','berv','topoc','bary','atmos_corr','star_corr','npix']);r.writerows(rows)

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.stats import binned_statistic_2d
from scipy.ndimage import map_coordinates
import sys
p=sys.argv[1] if len(sys.argv)>1 else 'kappa.fits'
def fits(fname):
    cards={}; h=0
    with open(fname,'rb') as f:
      while 'END' not in cards:
        buf=f.read(2880); assert len(buf)==2880;h+=2880
        for i in range(0,2880,80):
            l=buf[i:i+80].decode('ascii')
            k=l[:8].strip()
            if k=='END':cards[k]='';break
            if l[8:10]=='= ':cards[k]=l[10:].split('/')[0].strip()
    n,m=map(lambda x:int(cards[x]),['NAXIS1','NAXIS2'])
    assert int(cards['BITPIX'])==-32
    return cards,np.memmap(fname,dtype='>f4',offset=h,shape=(m,n))
hd,raw=fits(p)
def get(k):return float(hd[k])
ra0,de0=np.radians([get('CRVAL1'),get('CRVAL2')])
def toplane(ra,de):
    r,d=np.radians([ra,de]);a=r-ra0
    denom=np.sin(de0)*np.sin(d)+np.cos(de0)*np.cos(d)*np.cos(a)
    return np.degrees(np.cos(d)*np.sin(a)/denom), np.degrees((np.cos(de0)*np.sin(d)-np.sin(de0)*np.cos(d)*np.cos(a))/denom)
def toimage(X,Y):
    cd=np.array([[float(hd.get(f'CD{i}_{j}',hd.get(f'CDELT{i}',0) if i==j else 0)) for j in [1,2]] for i in [1,2]])
    xp,yp=np.linalg.solve(cd,np.array([X.flatten(),Y.flatten()]))
    return (xp+get('CRPIX1')-1).reshape(X.shape),(yp+get('CRPIX2')-1).reshape(Y.shape)
zz=np.linspace(0,20,20001)
DD=299792.458/70*cumulative_trapezoid(1/np.sqrt(.3*(1+zz)**3+.7),zz,initial=0)
dl=np.interp(.305,zz,DD); scal=180/np.pi/(dl/(1+.305)*1000)
b0=1-dl/np.interp(2.28,zz,DD)
def beta(z):return 1-dl/np.interp(z,zz,DD)
coords=(np.arange(100)-49.5)*20
x,y=np.meshgrid(coords,coords)
xx0,yy0=toplane(3.58958,-30.40511)
with open("dr2data.tsv") as f:
    for row in f:
        if row.startswith("RAJ2000\t"):
            assert row.strip().split("\t")==["RAJ2000","DEJ2000","zph","f115w","f150w","e_f115w","e_f150w","UsePhot"]
            next(f); next(f); break
    else: raise ValueError("Catalog header not found")
    ra,dec,z,f1,f2,df1,df2,flag=np.genfromtxt(f,delimiter="\t",comments="#",unpack=True)
def ks(k):
    fy,fx=np.meshgrid(np.fft.fftfreq(k.shape[0]),np.fft.fftfreq(k.shape[1]),indexing='ij')
    # Input axes are east (x), north (y); Nyquist cross-frequency rows/columns excluded to preserve reality.
    d=fx*fx+fy*fy;d[0,0]=1
    u=(fx*fx-fy*fy)/d; v=2*fx*fy/d
    v[:,k.shape[1]//2]=0;v[k.shape[0]//2,:]=0
    Z=np.fft.fft2(k)
    return np.fft.ifft2(u*Z).real + 1j*np.fft.ifft2(v*Z).real
rms=lambda a:np.sqrt(np.mean(np.abs(a)**2))
def blk(a,w):
    # average n sub-pixels per coarse pixel using mask weights
    m=np.broadcast_to(w,a.shape); n=a.shape[0]//100
    return (a*m).reshape(100,n,100,n).sum((1,3))/m.reshape(100,n,100,n).sum((1,3))
fine=(np.arange(400)-199.5)*5
xx,yy=np.meshgrid(fine,fine)
xp,yp=toimage(xx*scal+xx0,yy*scal+yy0)
fineA=map_coordinates(raw,(yp,xp),order=1)
Kap=blk(fineA,1)
ra1,de1=toplane(ra,dec);U=(ra1-xx0)/scal;V=(de1-yy0)/scal
assert len(z)==61648, "Unexpected UNCOVER source count"
fluxlimit=3631*10**(-.4*27.5)*1e8
print('catalog rows',len(z),'cut (10 nJy)',fluxlimit,'beta2.28',b0,'kappa percentiles',np.quantile(Kap,[0,.25,.5,.95,.99,1]))
H=ks(Kap)
edges=np.linspace(-1000,1000,101)


for group,sel in [('all',flag==1),('bright',(flag==1)&((f1>fluxlimit)|(f2>fluxlimit))),('bright+SNR4',(flag==1)&((f1>fluxlimit)|(f2>fluxlimit))&((f1>4*df1)|(f2>4*df2)))]:
  ix=(abs(U)<1000)&(abs(V)<1000)&np.isfinite(z)&(z>.45)&sel
  d,w=z[ix],beta(z[ix])
  def hist(a=None):return np.histogram2d(V[ix],U[ix],bins=[edges,edges],weights=a)[0]
  counts=hist()
  available=counts>0
  localz=binned_statistic_2d(V[ix], U[ix], d, statistic='median', bins=(edges,edges)).statistic
  localz=np.where(np.isfinite(localz),localz,2.28)
  B=beta(localz)
  k0=b0*Kap
  q=B/b0
  ok=available&(k0<.7)&(q*k0<.7)
  gg=H[ok]*B[ok]
  code=gg/(1-k0[ok]); physical=gg/(1-q[ok]*k0[ok])
  ratio=(1-q[ok]*k0[ok])/(1-k0[ok])
  diff=np.abs(code-physical)
  print(group, 'sources',len(d),'pixels',ok.sum(),'ratio 5/50/95%',np.round(np.quantile(ratio,[.05,.50,.95]),6),
        'relative errors over 10%', np.sum(abs(ratio-1)>.1),
        'shear RMS difference',round(rms(diff),6),
        'RMS reference',round(rms(physical),6),
        'reference kappa cut retained / joint', np.count_nonzero(available&(k0<.7)),ok.sum())

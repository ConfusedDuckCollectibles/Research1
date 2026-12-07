"""Arithmetic replay and an optional DR10 local-contrast check."""
from pathlib import Path
import argparse,math
import numpy as np
from scipy.signal import fftconvolve
AS_PER_RAD=180*3600/math.pi
def numbers():
    d=3.6e6;D=210
    rho=AS_PER_RAD*math.atan((D/2)/d)
    A=math.pi*rho*rho
    area10=100
    used=10**(.4*(28.1-20.7))
    g0=28.1-2.5*math.log10(A)
    r0=27.5-2.5*math.log10(A)
    M0=10**(.4*(5.12-(g0-5*math.log10(d/10)))-.601+1.294*(g0-r0))
    print('Angular diameter, aperture area:',2*rho,A)
    print('Matching fixed-SB g,r, and conditional stellar mass:',g0,r0,M0)
    print('10 by 10 fixed-SB g,r:',28.1-2.5*math.log10(area10),27.5-2.5*math.log10(area10))
    print('Implied published area, diameter kpc, flux ratio:',used,2*d*math.tan(math.sqrt(used/math.pi)/AS_PER_RAD)/1000,used/A)
    return rho
def readfits(path):
    b=Path(path).read_bytes()
    c={}
    for i in range(0,len(b),80):
        t=b[i:i+80].decode('ascii')
        if t[:8]=='END     ':break
        if t[8:10]=='= ':c[t[:8].strip()]=t[10:].split('/')[0].strip().strip("'").strip()
    assert c['BITPIX']=='-32'
    ns=tuple(int(c[f'NAXIS{i}']) for i in range(1,int(c['NAXIS'])+1))
    assert ns[-1]==2 and c['BANDS']=='gr'
    off=2880*((i+80+2879)//2880)
    a=np.frombuffer(b,dtype='>f4',offset=off,count=math.prod(ns)).reshape(ns[::-1]).astype(float)
    pix=abs(float(c['CD1_1']))*3600
    assert abs(pix-.262)<1e-7
    return a,pix,(float(c['CRPIX1'])-1,float(c['CRPIX2'])-1),c
def scan(path,r):
    im,pix,(cx,cy),hdr=readfits(path)
    n=int(np.ceil(2.5*r/pix))+2
    axy=np.arange(-n,n+1)*pix
    dist=np.hypot(axy,axy[:,None])
    aperture=dist<=r
    ann=(dist>=1.5*r)&(dist<=2.5*r)
    k=aperture.astype(float)-ann*(aperture.sum()/ann.sum())
    y,x=np.indices(im[0].shape)
    yy,xx=im[0].shape
    valid=(x>=n)&(y>=n)&(x<xx-n)&(y<yy-n)&(np.hypot(x-cx,y-cy)*pix>25)
    anchor=(abs(x-cx)<.75)&(abs(y-cy)<.75)
    print('RA, DEC',hdr['CRVAL1'],hdr['CRVAL2'],'pixels per plane', im[0].shape,'aperture arcsec²',aperture.sum()*pix**2)
    for b,A in zip('gr',im):
        F=fftconvolve(A,k,mode='same')
        B=F[valid]
        baseline=np.median(B)
        sig=1.4826022185*np.median(np.abs(B-baseline))
        flux=np.mean(F[anchor])-baseline
        depth=22.5-2.5*np.log10(3*sig)
        sample=0
        # A direct stencil gives the same center and surrounding values.
        for i,j in ((int(cy),int(cx)),(int(cy)+50,int(cx)-35),(int(cy)-29,int(cx)+41)):
            pp=A[i-n:i+n+1,j-n:j+n+1]
            direct=pp[aperture].sum()-pp[ann].mean()*aperture.sum()
            assert abs(direct-F[i,j])<1e-10
            sample+=1
        assert sample==3
        print(b,'center contrast [nanomaggies]',flux,'robust-sigma units',flux/sig,'3sigma contrast mag',depth)
if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument("images",nargs="*")
    a=arg.parse_args()
    r=numbers()
    for p in a.images:scan(p,r)

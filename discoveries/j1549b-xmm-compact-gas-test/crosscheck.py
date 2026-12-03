"""Independent TAN count and RMF summation, analytic temperature-cell envelope."""
from contextlib import redirect_stdout
from io import StringIO
with redirect_stdout(StringIO()):
    from calibrated import *
import gzip
def packed(path):
    raw=gzip.open(path,'rb').read()
    h={}
    for i in range(0,len(raw),80):
        card=raw[i:i+80].decode('ascii'); k=card[:8].strip()
        if k=='END': break
        if card[8:10]=='= ':h[k]=card[10:].split('/')[0].strip()
    off=2880*(1+i//2880)
    n,m=int(h['NAXIS1']),int(h['NAXIS2'])
    a=np.frombuffer(raw,'>i4',n*m,off).reshape(m,n)
    return h,a
total=0
for cam in cameras:
    for b in (2,3):
        h,a=packed(f'fits/P0763160201{cam}IMAGE_{b}000.FTZ')
        rad=pi/180
        dec,b0,dra=bdec*rad,float(h['CRVAL2'])*rad,(bra-float(h['CRVAL1']))*rad
        cd=np.cos(b0)*np.cos(dec)*np.cos(dra)+np.sin(b0)*np.sin(dec)
        xi=np.cos(dec)*np.sin(dra)/cd/rad
        eta=(np.cos(b0)*np.sin(dec)-np.sin(b0)*np.cos(dec)*np.cos(dra))/cd/rad
        x=xi/float(h['CDELT1'])+float(h['CRPIX1'])-1; y=eta/float(h['CDELT2'])+float(h['CRPIX2'])-1
        yy,xx=np.indices(a.shape)
        total+=a[((xx-x)**2+(yy-y)**2)<25].sum()
assert total==764
print('Manual FITS/TAN raw count verified:',total)

# Reconstruct channel distributions by a separate accumulation into a dense
# response matrix for the three on-target calibration files.
for cam,rmf in zip(cameras,('m1_e16_im_pall_c.rmf','m2_e16_im_pall_c.rmf','epn_e3_ff20_sdY9.rmf')):
    E,rsp=cal[cam][0]
    with fits.open('cal/'+rmf) as f, fits.open(f'cal/P0763160201{cam}SRCARF0001.FTZ') as g:
        ss=f[1].data; eb=f['EBOUNDS'].data; gs=g[1].data
        d=np.zeros((len(E),len(eb)),float)
        es=(np.asarray(ss['ENERG_LO'],float)+ss['ENERG_HI'])/2
        ii=np.searchsorted(es,E)
        for k,j in enumerate(ii):
            row=ss[j]; starts=np.atleast_1d(row['F_CHAN']); ns=np.atleast_1d(row['N_CHAN'])
            idx=np.concatenate([np.arange(a,a+b) for a,b in zip(starts[:row['N_GRP']],ns[:row['N_GRP']])])-eb['CHANNEL'][0]
            d[k,idx]=np.atleast_1d(row['MATRIX'])[:len(idx)]
        use=((eb['E_MIN']+eb['E_MAX'])>=1)&((eb['E_MIN']+eb['E_MAX'])<4)
        v=d[:,use]@np.ones(use.sum())
        de=ss['ENERG_HI'][ii]-np.asarray(ss['ENERG_LO'][ii],float)
        da=np.interp(E,(gs['ENERG_HI']+gs['ENERG_LO'])/2,gs['SPECRESP'])
        np.testing.assert_allclose(v*de*da,rsp,rtol=4e-7,atol=1e-9)
print('Independent dense vs sparse folding agrees for all three center RMFs.')

# The Gaunt interpolation is a positive convex combination of four corners.
# For a T interval use the minimum over all corner combinations that can be
# selected in its range. Combine this with the worst thermal factors separately.
def ming(E,lo,hi,Z):
    gg=np.log10(Z**2*.013605693/np.array([hi,lo]))
    j0=int(np.floor((gg[0]-xg)/dx)); j1=int(np.ceil((gg[1]-xg)/dx))
    elo=np.floor((np.log10(E/hi)-xu)/dx).astype(int)
    ehi=np.ceil((np.log10(E/lo)-xu)/dx).astype(int)
    assert np.all(ehi-elo<=2) and np.all(ehi<nu)
    stack=np.stack([gt[np.minimum(elo+k,ehi),j0:j1+1].min(axis=1) for k in range(3)])
    return stack.min(axis=0)

def envelop(lo,hi,nh=0.,gal=3.47e20,ret=.5):
    ne=PE/V/(kev*hi)
    L=1.426e-27*sqrt(hi*1.160451812e7)*ne*ne*V
    vals=[]
    for cam,exp in zip(cameras,exps):
        pcs=[]
        for E,rsp in cal[cam]:
            u=ze*E
            ph=ze*L/hi*np.exp(-u/lo)/(4*pi*DL**2)/(E*kev)
            a=np.exp(-gal*sigma(E)-nh*sigma(u))
            g=(ming(u,lo,hi,1)+.34*ming(u,lo,hi,2))/1.17
            pcs.append(float((ph*a*g*rsp).sum()*exp))
        vals.append(min(pcs))
    return ret*sum(vals)
for nh in (0.,1e22,2e22,4.9e22):
    z=np.linspace(.7,2,131)
    vals=np.array([envelop(a,b,nh) for a,b in zip(z[:-1],z[1:])])
    print('Continuous T interval lower count envelope, screen',nh,':',vals.min(), 'at',z[vals.argmin()])
    if nh<=2e22: assert vals.min()>u95

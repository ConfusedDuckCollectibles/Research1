"""Fold specified J1549B sphere models through public XMM EPIC responses."""
from pathlib import Path
from math import pi,cos,sqrt
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.interpolate import RegularGridInterpolator
from scipy.special import k0e
from scipy.stats import chi2
from scipy.optimize import brentq

cameras=['M1S001','M2S002','PNS003']
# Approx B centering from Hall+ Fig. 5, near the A/B X-ray blend.
adec=12+45/60+9.1/3600
ara=(15+49/60+38.71/3600)*15
bdec=adec-1.9/3600
bra=ara+1.2/(3600*cos(adec*pi/180))
R=(12,16,20,24,32,40,60,90)
obs={r:0 for r in R}; exps=[]
for cam in cameras:
    nu=np.zeros(len(R),int); ex=[]
    for b in (2,3):
        pre=f'fits/P0763160201{cam}'; post=f'{b}000.FTZ'
        h=fits.open(pre+'IMAGE_'+post)[0]
        e=fits.open(pre+'EXPMAP'+post)[0]
        w=WCS(h.header,naxis=2).celestial
        assert np.allclose(w.proj_plane_pixel_scales()[0].value,4/3600)
        xx0,yy0=w.world_to_pixel_values(bra,bdec)
        ax,ay=w.world_to_pixel_values(ara,adec)
        fy,fx=np.indices(h.data.shape)
        rr=((fx-xx0)**2+(fy-yy0)**2)*16
        for i,r in enumerate(R):
            nu[i]+=h.data[rr<r*r].sum()
        select=rr<20**2
        ex.append(np.percentile(e.data[select],10))
        if b==2:
            # Convert source 0001 extraction region's 0.05 arcsec coordinate grid.
            reg=fits.getdata(f'cal/P0763160201{cam}SRSPEC0001.FTZ','REGION')[0]
            print(cam,'A/B pixels',ax,ay,xx0,yy0,'SRSPEC region',list(reg))
    for r,n in zip(R,nu):obs[r]+=n
    exps.append(min(ex))
    print(cam,'soft counts',dict(zip(R,nu.tolist())),'near-target lower-map exposure',round(exps[-1]))
assert obs[20]==764
u95=chi2.ppf(.95,2*(obs[20]+1))/2
print('All-camera soft counts',obs,'upper total 20-arcsec mean',u95)

# Photoelectric cross section in units of cm²/H from Morrison & McCammon 1983 table 1.
edge=np.array([.03,.1,.284,.4,.532,.707,.867,1.303,1.840,2.471,3.210,4.038,7.111,8.331,10.])
cc=np.array([
[17.3,608.1,-2150.],[34.6,267.9,-476.1],[78.1,18.8,4.3],[71.4,66.8,-51.4],
[95.5,145.8,-61.1],[308.9,-380.6,294.],[120.6,169.3,-47.7],
[141.3,146.8,-31.5],[202.7,104.7,-17.],[342.7,18.7,0.],
[352.2,18.7,0.],[433.9,-2.4,.75],[629.,30.9,0.],[701.2,25.2,0.]])
def sigma(E):
    E=np.clip(E,.030001,9.999999)
    a,b,c=cc[np.searchsorted(edge,E,'right')-1].T
    return 1e-24*(a+E*b+E**2*c)/E**3

rows=[s.split('#')[0].split() for s in Path('cal/gauntff.dat').read_text().splitlines()]
rows=[v for v in rows if v]
ng,nu=map(int,rows[1]); xg,xu,dx=[float(rows[i][0]) for i in (2,3,4)]
gt=np.array([[float(x) for x in v] for v in rows[5:5+nu]])
assert gt.shape==(nu,ng)
tab=RegularGridInterpolator((xu+dx*np.arange(nu),xg+dx*np.arange(ng)),gt)
def gff(E,T,kind='VanHoof'):
    u=E/T
    if kind=='Born':return sqrt(3)/pi*k0e(u/2)
    def at(Z):return tab(np.c_[np.log10(u),np.full(E.shape,np.log10(Z**2*.013605693/T))])
    return (at(1)+.34*at(2))/1.17

def load_response(cam,rmf):
    with fits.open('cal/'+rmf) as f:
        s=f[1].data
        e=(np.array(s['ENERG_LO'],float)+s['ENERG_HI'])/2
        de=np.array(s['ENERG_HI'],float)-s['ENERG_LO']
        eb=f['EBOUNDS'].data
        ch=(eb['E_MIN']+eb['E_MAX'])/2
        take=(ch>=.5)&(ch<2)
        low=int(eb['CHANNEL'][0])
        prob=[]
        for row in s:
            z=0.; i=0
            pars=[np.atleast_1d(row[k]) for k in ('F_CHAN','N_CHAN','MATRIX')]
            for fc,nc in zip(*[a[:int(row['N_GRP'])] for a in pars[:2]]):
                v=np.array(pars[2][i:i+nc],float)
                z+=v[take[fc-low:fc-low+nc]].sum()
                i+=nc
            prob.append(z)
        prob=np.asarray(prob)
        assert prob.min()>=0 and prob.max()<1.06
    with fits.open(f'cal/P0763160201{cam}SRCARF0001.FTZ') as a:
        s=a['SPECRESP'].data
        area=np.interp(e,(s['ENERG_LO']+s['ENERG_HI'])/2,s['SPECRESP'],left=0,right=0)
    keep=(e>=.2)&(e<=2.6)&(prob>0)
    print(rmf,'effective soft-band acceptance at input 0.5/0.8/1.0/1.5/2.0',np.interp([.5,.8,1.,1.5,2.],e,prob).round(4))
    return e[keep],de[keep]*area[keep]*prob[keep]

cal={}
for i,cam in enumerate(cameras):
    rms=[f'm{i+1}_e16_im_pall_{p}.rmf' for p in 'cwo'] if i<2 else ['epn_e3_ff20_sdY9.rmf']
    cal[cam]=[load_response(cam,p) for p in rms]

pc=3.085677581491367e18
ze=3.363; DA=1725.26844e6*pc; DL=DA*ze**2
kev=1.602176634e-9
EG=8.1e60 # one deliberately lower tSZ energy, not a joint-confidence construction
V=4*pi/3*(12e3*pc)**3; PE=2/3*(.613/1.17)*EG
def predict(T,N_intr,ff='VanHoof',proof=1,gal=3.47e20,r=12):
    n=PE/V/(kev*T)
    L=1.426e-27*sqrt(T*1.160451812e7)*n*n*V
    vals=[]
    for cam,expo in zip(cameras,exps):
        pcs=[]
        for E,rsp in cal[cam]:
            u=ze*E
            ph=ze*L/T*np.exp(-u/T)/(4*pi*DL**2)/(E*kev)
            a=np.exp(-gal*sigma(E)-N_intr*sigma(u))
            pcs.append(float((ph*a*gff(u,T,ff)*rsp).sum()*expo))
        vals.append(pcs)
    # Min across published MOS position matrices independently per detector,
    # additional relative retention factor proof and rescaled physical radius r.
    return sum(min(v) for v in vals)*proof*(12/r)**3

for f in (.50,.65,1.0):
    print('Assumed relative retention vs source ARFs',f)
    for T in (.7,.8,1.,1.25,1.5,1.75,2.,3.,4.,5.,8.,10.):
        no=predict(T,0,proof=f)
        N=0. if no<=u95 else brentq(lambda x:predict(T,x*1e22,proof=f)-u95,0,100)
        print(f'T {T:4.2f} foreground-only {no:9.2f}; same as A N_H~4.9e22 {predict(T,4.9e22,proof=f):9.2f}; critical source screen in 1e22 {N:.4f}')
print('Independently approximated Born vs tabulated Gaunt at T=0.7/1/2 kev, response-folded foreground-only')
for T in (.7,1.,2.):print(T,predict(T,0,'Born'),predict(T,0))

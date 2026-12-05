from pathlib import Path
import re
import numpy as np
def value(line):
    t=line[10:].strip()
    if t.startswith("'"):
        return t[1:t.index("'",1)].strip()
    t=t.split('/')[0].strip()
    if t in ['T','F']:return t=='T'
    try: return int(t)
    except ValueError:
        try:return float(t.replace('D','E'))
        except ValueError:return t
def read(path):
    with open(path,'rb') as f:
        off=0
        while off< Path(path).stat().st_size:
            f.seek(off); cards={}
            done=False
            while not done:
                block=f.read(2880)
                if len(block)!=2880:raise EOFError()
                for i in range(0,2880,80):
                    l=block[i:i+80].decode('ascii'); k=l[:8].strip()
                    if k=='END':done=True;break
                    if l[8:10]=='= ':cards[k]=value(l)
            bo=cards['BITPIX']; shape=tuple(cards[f'NAXIS{j}'] for j in range(cards['NAXIS'],0,-1))
            dat=f.tell()
            bs=0 if not shape else int(np.prod(shape))*abs(bo)//8
            dt={-32:'>f4',-64:'>f8',8:'>u1',16:'>i2',32:'>i4',64:'>i8'}[bo]
            z=np.memmap(path,dtype=dt,mode='r',offset=dat,shape=shape) if shape else None
            yield cards,z
            off=dat+(bs+2879)//2880*2880
from urllib.request import urlopen
from hashlib import sha256
from scipy.optimize import least_squares
from scipy.integrate import quad
from numpy.polynomial.polynomial import polyvander
REST=np.array([2796.3543,2803.5315])
C=299792.458
ZQ=8.129
SHORT='jw12761-o001_t001-s000000001_nirspec_'
FITS={
 SHORT+'f100lp-g140h-s200a1-s200a2_x1d.fits':'182aa9285c291575e5b0aae314494b005857bf65840a7e84638fbf4783eb3b8e',
 SHORT+'f170lp-g235h-s200a2-s200a1_x1d.fits':'733b7974092e9a36a000f173e58718ec8ecd97e5440de273286b915f69ac961b',
 'jw12761001001_03106_00001_nrs2_x1d.fits':'9d126e4a681f147889edab89dfce3071a22cff71586ec697a121d253ec6b55af',
 'jw12761001001_03106_00002_nrs2_x1d.fits':'389a27d7a937437c37243f961efe770c35a8087cd48450754e06d8aab8a2f962',
 'jw12761001001_03108_00001_nrs2_x1d.fits':'14ac940d6b8fe4bc21c73ce15852797af2470ce3223464305c76ab73168b5845',
 'jw12761001001_03108_00002_nrs2_x1d.fits':'f0978abae9a36c9bbc627e18ecea989f92a8233a02b88cc930ea86e92b6c015d'}
PDF='dcc2d1079d36abfc323fa2bdde9970ed6f2eaacf5e1c9151b6a50212a8029f12'
def fetch(p,url,h):
    if not p.exists():
        with urlopen(url,timeout=120) as data:p.write_bytes(data.read())
    assert sha256(p.read_bytes()).hexdigest()==h, f'Unexpected bytes for {p}; MAST may have changed calibration'
def extract(path,src=False):
    H=list(read(path)); ph=H[0][0]
    assert ph['CAL_VER']=='3.0.0' and ph['CRDS_CTX']=='jwst_1584.pmap'
    h,B=next((h,t) for h,t in H if h.get('EXTNAME')=='EXTRACT1D' and (not src or (h.get('SOURCEID')==1 and h.get('SLTNAME')==ph['FXD_SLIT'] and h.get('SRCTYPE')=='POINT')))
    d=np.dtype([(h['TTYPE'+str(i)],{'D':'>f8','J':'>i4'}[h['TFORM'+str(i)]]) for i in range(1,h['TFIELDS']+1)])
    assert d.itemsize==h['NAXIS1']
    R=np.asarray(B).view(d).ravel()
    return ph,[R[k] for k in ('WAVELENGTH','FLUX','FLUX_ERROR','DQ')]
def uv(root):
    wlo,whi=np.array([142.5,147.5])*(1+ZQ)*1e-3
    print('UV observed window in micrometers:',wlo,whi)
    for j,file in enumerate(list(FITS)[:2]):
        h,(w,f,e,d)=extract(root/file)
        mask=(w>=wlo)&(w<=whi)&(e>0)&np.isfinite(f+e)&(d&1==0)
        print(h['GRATING'],h['FILTER'],f'range {w.min():.7f}–{w.max():.7f}',int(mask.sum()),'valid UV window points')
        if j==1:
            assert not mask.any()
            continue
        X=np.column_stack([np.ones(mask.sum()),w[mask]/(1+ZQ)*1000-145])
        scale=1e-23*2.99792458e18/(w[mask]*1e4)**2
        y,e=f[mask]*scale,e[mask]*scale
        keep=np.ones(y.size,bool)
        for _ in range(10):
            b=np.linalg.lstsq(X[keep]/e[keep,None],y[keep]/e[keep],rcond=None)[0]
            k=np.abs((y-X@b)/e)<3
            if np.array_equal(k,keep):break
            keep=k
        f0=b[0]
        dL=(1+ZQ)*C/67.66*quad(lambda z:1/np.sqrt(.3111*(1+z)**3+.6889),0,ZQ)[0]
        fJy=f0*(1450*(1+ZQ))**2/2.99792458e18/1e-23
        Mab=-2.5*np.log10(fJy/3631)-(5*np.log10(dL)+25)+2.5*np.log10(1+ZQ)
        print(f'UV archived fit f_lambda={f0:.5e}, M1450={Mab:.4f}, N={keep.sum()}')
        assert 3.25e-19<f0<3.33e-19
def fig_uv(pdf):
    import fitz
    pg=fitz.open(pdf)[6]
    D={d['seqno']:d for d in pg.get_drawings()}
    X=np.array([D[i]['rect'].x0 for i in [109,112,115,118,121,124,127,130]])
    Y=np.array([D[i]['rect'].y0 for i in [200,205,210,215]])
    ax,bx=np.polyfit(X,np.arange(1500,5001,500),1);ay,by=np.polyfit(Y,np.arange(4)*.025,1)
    xy=[]
    for item in D[312]['items']:
        pts=[(p.x,p.y) for p in item[1:] if isinstance(p,fitz.Point)]
        if not xy and pts:xy.append(pts[0])
        if pts:xy.append(pts[-1])
    pts=np.array(xy)
    w=ax*pts[:,0]+bx
    f=(ay*pts[:,1]+by)*1e-17
    grid=np.linspace(142.5*(1+ZQ),147.5*(1+ZQ),500)
    m=(w>grid[0])&(w<grid[-1])
    y=np.polyfit(w[m]/(1+ZQ)-145,f[m],1)[1]
    y2=np.polyfit(grid/(1+ZQ)-145,np.interp(grid,w,f),1)[1]
    assert abs(y-3.47e-19)<.01e-19 and abs(y2-3.47e-19)<.015e-19
    print(f'Figure 3 vector intercepts {y:.5e}, {y2:.5e}')
def velocities(w,z):return C*(w/(REST[:,None]*(1+z))-1)
def absorption(root):
    profiles=[]
    for key in list(FITS)[2:]:
        ph,(w,f,e,d)=extract(root/key,src=True)
        profiles.append((w*1e4,f*1e6,e*1e6,d))
        print(ph['FXD_SLIT'],ph['EXPOSURE'],key)
    comparisons=[]
    for win,n in [((25430,25640),2),((25430,25640),3),((25370,25680),3),((25455,25620),2)]:
        G=[]
        for w,y,e,d in profiles:
            v=(w>win[0])&(w<win[1])&(d&1==0)&(e>0)&np.isfinite(y+e)
            W=w[v]
            G.append((W,y[v],e[v],polyvander((W-25530)/200,n)))
        def obj(pars,split):
            z,s,*depth=pars
            vals=[]
            for j,(w,y,e,B) in enumerate(G):
                p=np.exp(-.5*(velocities(w,z)/s)**2)
                k=2*(j//2) if split else 0
                X=B*(1-np.array(depth[k:k+2])@p)[:,None]/e[:,None]
                beta=np.linalg.lstsq(X,y/e,rcond=None)[0]
                vals.extend(X@beta-y/e)
            return np.asarray(vals)
        sols=[least_squares(lambda p:obj(p,k),[8.1182,39]+[.58,.48]*(k+1),
            bounds=([8.112,20]+[0,0]*(k+1),[8.124,110]+[.98,.98]*(k+1)),x_scale='jac',ftol=1e-11) for k in (0,1)]
        ch=[np.sum(b.fun**2) for b in sols]
        z,s,*depth=sols[1].x
        cov=np.linalg.inv(sols[1].jac.T@sols[1].jac)
        se=np.sqrt(np.diag(cov))
        print(win,'continuum order',n,f'Δχ²={ch[0]-ch[1]:.3f}',f'z_abs={z:.7f}',f'dv_km_s={C*(z-ZQ)/(1+ZQ):.1f}',f'depths A2 blue/red,A1 blue/red: {np.round(depth,3)}')
        assert 8.1181<z<8.1185 and depth[0]<depth[1] and depth[2]>depth[3]
        assert 9<ch[0]-ch[1]<16
        # Different estimator: fix centers, fit only sidebands, sum absorption pixels directly.
        ews=[]
        for w,y,e,B in G:
            v=velocities(w,z)
            mask=~np.any(np.abs(v)<150,axis=0)
            X=B[mask]/e[mask,None]
            beta=np.linalg.lstsq(X,y[mask]/e[mask],rcond=None)[0]
            continuum=B@beta
            dw=np.gradient(w)/(1+z)
            Ws=[float(np.sum(dw[a]*(1-y[a]/continuum[a]))) for a in (np.abs(v)<75)]
            ews.append(Ws)
        ews=np.array(ews)
        print('direct rest equivalent widths Å, four rows:',np.round(ews,3).tolist())
        comparisons.append(ews)
        assert ews[:2,0].mean()<ews[:2,1].mean() and ews[2:,0].mean()>ews[2:,1].mean()
def main(root):
    root.mkdir(parents=True,exist_ok=True)
    for f,h in FITS.items():
        fetch(root/f,'https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/'+f,h)
    fetch(root/'quasar.pdf','https://arxiv.org/pdf/2611.31385v1',PDF)
    absorption(root)
    uv(root)
    fig_uv(root/'quasar.pdf')
if __name__=='__main__':
    import sys
    main(Path(sys.argv[1] if len(sys.argv)>1 else 'inputs'))

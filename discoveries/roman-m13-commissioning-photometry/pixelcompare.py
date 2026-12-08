import roman_datamodels as rd,numpy as np
from scipy.spatial import cKDTree
F=['r0105501001001004001_0001_wfi02_f146_cat.parquet.npz','r0105502001001008001_0001_wfi14_f146_cat.parquet.npz']
c=np.cos(np.deg2rad(36.45));diff=[]
a,b=[dict(np.load(f)) for f in F]
for d in (a,b):
 m=np.isfinite(d['ra'])&np.isfinite(d['dec'])
 for k in d:d[k]=d[k][m]
 d['xy']=np.c_[d['ra']*c,d['dec']]*3600;d['tree']=cKDTree(d['xy'])
d,j=b['tree'].query(a['xy']); db,ib=a['tree'].query(b['xy'])
ma=(d<.15)&(np.arange(len(d))==ib[j])
nn0=a['tree'].query(a['xy'],k=2)[0][:,1];nn1=b['tree'].query(b['xy'],k=2)[0][j,1]
ma&=(nn0>1.5)&(nn1>1.5)
for z,h in [(a,np.arange(len(d))),(b,j)]:
 ma&=(z['image_flags'][h]&3==0)&(z['psf_flags'][h]==0)&(z['psf_flux'][h]>0)&(z['aper04_flux'][h]>0)&(z['aper08_flux'][h]>0)&np.isfinite(z['fwhm'][h])&(z['psf_flux_err'][h]>0)&(z['psf_flux'][h]>30*z['psf_flux_err'][h])
ix=np.flatnonzero(ma);j1=j[ma]
coords=tuple((a[k][ix]+b[k][j1])/2 for k in ['ra','dec'])
def extract(f):
 with rd.open(f) as DM:
  print(f,DM.meta.exposure.start_time.isot,DM.meta.photometry,flush=True)
  x,y=DM.meta.wcs.invert(*coords)
  Z=np.asarray(DM.data);Q=np.asarray(DM.dq)
  result=np.full((len(x),4),np.nan)
  for k,(cx,cy) in enumerate(zip(x,y)):
   i,j=round(cx),round(cy)
   if not 15<i<Z.shape[1]-15 or not 15<j<Z.shape[0]-15:continue
   I=Z[j-14:j+15,i-14:i+15];q=Q[j-14:j+15,i-14:i+15];xx,yy=np.meshgrid(np.arange(i-14,i+15),np.arange(j-14,j+15))
   r=np.hypot(xx-cx,yy-cy); good=np.isfinite(I)&(q&3==0)
   if np.any((r<5)&~good):continue
   bg=np.median(I[good&(r>=9)&(r<13)])
   P=I-bg
   inner=(r<3.0)&good; w=np.maximum(P[inner],0);xy=[np.sum(w*v[inner])/w.sum() for v in (xx,yy)] if w.sum()>0 else [cx,cy]
   if np.hypot(cx-xy[0],cy-xy[1])>1.2:continue
   rad=np.hypot(xx-xy[0],yy-xy[1])
   # area-weighted exact subpixel quadrature, same rule both exposures
   vals=[]
   for rn in (3.5,5,7,8.5):
    s=np.zeros_like(P,dtype=float)
    for u0 in (np.arange(7)+.5)/7-.5:
     for v0 in (np.arange(7)+.5)/7-.5:s+=(xx+u0-xy[0])**2+(yy+v0-xy[1])**2<=rn*rn
    sel=s>0
    if np.any(sel&~good):break
    vals.append(np.sum(P[sel]*s[sel]/49))
   if len(vals)==4 and min(vals)>0:result[k]=vals
  return result
v0,v1=[extract(f)for f in ['oct_wfi02.asdf','nov_wfi14.asdf']]
ok=np.isfinite(v0[:,3])&np.isfinite(v1[:,3])
print('valid independent pixel measurements',ok.sum(),'of',len(ix))
for r in range(4):
 print(r,np.quantile(v1[ok,r]/v0[ok,r],[.1,.5,.9]))
print('psf ratio same clean sample',np.quantile(b['psf_flux'][j1[ok]]/a['psf_flux'][ix[ok]],[.1,.5,.9]))
print('pixel r3.5-to-r8.5 double ratio',np.quantile((v1[ok,0]/v1[ok,3])/(v0[ok,0]/v0[ok,3]),[.1,.5,.9]))

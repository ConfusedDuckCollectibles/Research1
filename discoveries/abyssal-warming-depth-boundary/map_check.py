from pathlib import Path
import hashlib, fitz, numpy as np
from scipy.io import loadmat,netcdf_file
from scipy.spatial import cKDTree
from scipy.optimize import minimize_scalar
from collections import Counter
pdf=next(Path('.').glob('*DS1.pdf'))
assert hashlib.sha256(pdf.read_bytes()).hexdigest()=='3aa7ce9d33d7a9169bbd79c013bfd6b5960e16dd46b8fd6a6c40a5f56c0c3b2e'
d=fitz.open(pdf)
paths=d[5].get_drawings()
mat=loadmat('bins_165km.mat')
lat,lon,dy,dx=[np.ravel(mat[k]) for k in ['glat_all','glon_all','dlat_all','dlon_all']]
# Map frame and color calibration read from actual paths.
o=next(x['rect'] for x in paths if len(x['items'])==60 and 360<x['rect'].y0<370 and x['rect'].width>300);top=o.y0;bottom=o.y1;left=o.x0;right=o.x1;x0=(left+right)/2;y0=(top+bottom)/2
rx=(right-left)/2;ry=(bottom-top)/2
th=np.deg2rad(lat)
for _ in range(12):
 th-=(2*th+np.sin(2*th)-np.pi*np.sin(np.deg2rad(lat)))/(2+2*np.cos(2*th))
X=x0+rx*np.cos(th)*(((lon-30)%360)/180-1)
Y=y0-ry*np.sin(th)
T=cKDTree(np.column_stack([X,Y]))
# Colorbar has 63 contour intervals; each swatch draws lower endpoint hue.
cs=[(q['rect'].x0,q['rect'].x1,q['fill']) for q in paths if q['fill'] is not None and 576.30<q['rect'].y0<576.34 and 582.96<q['rect'].y1<583.02 and 4<q['rect'].width<6 and len(q['items'])>100]
cs.sort()
base=np.array([q[2] for q in cs]);print('bar colors',len(base));print(base[:3],base[-3:])
def cv(C):
 a=base[:-1]; b=base[1:]; delta=b-a
 u=np.clip(np.einsum('ij,ij->i',C-a,delta)/np.maximum(np.einsum('ij,ij->i',delta,delta),1e-20),0,1)
 err=np.linalg.norm(a+u[:,None]*delta-C,axis=1)
 j=np.argmin(err)
 return -4+8*(j+u[j])/63,err[j]
f={}
other=[]
for i in range(17857,35510):
 q=paths[i];r=q['rect']
 if q['fill'] is None or len(q['items'])!=4 or not (top<=r.y0<=r.y1<=bottom):continue
 tx=(r.x0+r.x1)/2;ty=(r.y0+r.y1)/2
 ds,k=T.query([tx,ty]); v,err=cv(np.array(q['fill']))
 if ds<.45 and err<.005:f.setdefault(k,[]).append((i,v,ds,err,np.array(q['fill'])))
 else:other.append((i,ds,err))
print('assigned/k/other',sum(map(len,f.values())),len(f),len(other),Counter(map(len,f.values())))
print('pos coverage',min(z[0][0] for z in f.values()),max(z[-1][0] for z in f.values()))

for k in [16822]:
 print('Figure 3b example bin',k+1,lat[k],lon[k]-360,dy[k],dx[k],f[k][-1][1])
 for file,key in [('bin16822_etopo1.nc','altitude'),('bin16822_etopo2022.nc','z')]:
  ds=netcdf_file(file,mmap=False); a=ds.variables; dep=-a[key].data
  li=np.abs(a['latitude'].data-lat[k])<=dy[k]/2
  lj=np.abs((a['longitude'].data-lon[k]+180)%360-180)<=dx[k]/2
  dep=dep[np.ix_(li,lj)]
  # UNESCO standard depth-to-pressure approximation at this latitude.
  ss=np.sin(np.deg2rad(lat[k]))**2; g=9.780318*(1+(5.2788e-3+2.36e-5*ss)*ss); p=4000
  z=((((-1.82e-15*p+2.279e-10)*p-2.2512e-5)*p+9.72659)*p)/(g+1.092e-6*p)
  print(file,'count',dep.size,'deepest',float(dep.max()),'4000 dbar approx depth',z,'at least as deep',int((dep>=z).sum()))
 # Independently sample raster output from the bin center.
 page=d[5]; px=page.get_pixmap(matrix=fitz.Matrix(5,5),alpha=False)
 im=np.frombuffer(px.samples,dtype=np.uint8).reshape(px.height,px.width,3)/255
 xp,yp=round(X[k]*5),round(Y[k]*5)
 rmetric=[]
 for cy in range(yp-2,yp+3):
  for cx in range(xp-2,xp+3):
   v,er=cv(im[cy,cx]);rmetric.append((v,er))
 good=[v for v,er in rmetric if er<.012]
 assert good
 print('raster map color, median',float(np.median(good)))
R=6371000.0
phi=np.deg2rad(lat[0]);area=R*np.deg2rad(dy[0])*2*R*np.arcsin(abs(np.cos(phi)*np.sin(np.deg2rad(dx[0]/2))))
print('A0',area,'sum values',sum(vv[-1][1] for vv in f.values()),'TW/year est',sum(vv[-1][1] for vv in f.values())*area*1e-9*(365.25*24*3600)/1e12)

"""Second extraction route: Poppler raster, not PDF vector coordinates."""
import numpy as np
from PIL import Image
from scipy.stats import t
import json

im=np.asarray(Image.open("check-23.png").convert("RGB")).astype(int)
s=480/72
def mask(bounds, rgb, tol=12):
    x0,y0,x1,y1=[round(p*s) for p in bounds]
    z=im[y0:y1,x0:x1]
    return np.max(abs(z-np.array(rgb)),axis=2)<=tol,y0
def get_ticks(b):
    k,y0=mask(b,[0,0,0])
    ix=np.where(k.sum(axis=1)>=9)[0]
    g=np.split(ix,np.where(np.diff(ix)>1)[0]+1)
    return [(r.mean()+y0)/s for r in g if len(r)>0]
ticks=get_ticks([428.8,160,431.3,206])
assert len(ticks)==3
yslope=np.diff(ticks).mean()/2.5
def bar(b,col):
    z,y=mask(b,col)
    ix=np.where(z.any(axis=1))[0]
    assert len(ix)>15
    return ((ix[0]+ix[-1])/2+y)/s,((ix[-1]-ix[0])/2)/s
a,e=bar([580.54,175,581.25,182.5],[0,25,101])
b,f=bar([580.54,184.15,581.25,192],[199,194,186])
difference=(b-a)/yslope
ses=np.array([e,f])/yslope
ns=np.array([433,448])
df=ses.dot(ses)**2/np.sum(ses**4/(ns-1))
p=2*t.sf(abs(difference)/np.linalg.norm(ses),df)
v=json.load(open('ctad_geometry.json'))['evoke+']['130']
assert abs(p-v["two_sided_p"])<.016
assert .045<p<.085
print("Poppler independent EVOKE+ week 130:",difference,ses,df,p)

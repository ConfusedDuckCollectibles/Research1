from PIL import Image
import numpy as np
from scipy.interpolate import PchipInterpolator
from nfw import lens,D
from extract import trace
img=Image.open("m2d_gamma_B1938_A.png").convert("RGB"); img.thumbnail((1050,700)); a=np.asarray(img,dtype=int)
x1,x2=283.5,649.
y1,y2=152.,275.
x=np.arange(575,890)
colors=[(255,127,14),(31,119,180),(44,160,44)]
# Median PL solid visually lies above its dashed counterpart.
d=((a[:210,x,:]-colors[0])**2).sum(axis=2)
d[:48]=1e6
marks=[]
for j,k in enumerate(x):
 rr=np.where(d[:,j]<1200)[0]
 if len(rr):marks.append((k,rr[rr<rr[0]+4].mean()))
P=np.array(marks)
ss=6+(P[:,0]-x1)/(x2-x1); g=-.5-(P[:,1]-y1)/(2*(y2-y1))
f=PchipInterpolator(ss,g)
m=np.linspace(7.05,12.,900)
c=trace('cm_B1938_A.png')[0](m)
for kind in (False,True):
 v,z=lens(10**m,10**c,.091,.123,kind)
 ff=PchipInterpolator(v,z)
 print('weighted?',kind)
 q=np.linspace(max(ss[0]+.02,v[0]+.001,6.85),min(ss[-1]-.02,v[-1]-.001,7.50),40)
 print('RMS/max',np.sqrt(np.mean((ff(q)-f(q))**2)),max(abs(ff(q)-f(q))))
 for t in [6.9,7.0,7.15]:print(t,float(f(t)),float(ff(t)))
for lab,m,c,r,z,M,s in D:
 print(lab,*[tuple(map(float,lens(10**m,10**c,r,z,k))) for k in (False,True)],'quoted',s)
